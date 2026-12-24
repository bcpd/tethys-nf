#!/usr/bin/env python3
"""Aggregate per-sample Sylph GTDB screen reports into a filtered, optionally expanded accession list."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

from tethys.annotations import open_text_maybe_gz


ACCESSION_RE = re.compile(r"(?<![A-Za-z0-9])(?:(?:RS|GB)_)?(GC[AF]_[0-9]{9}\.[0-9]+)(?![A-Za-z0-9])")


def normalize_accession(raw: str) -> str:
    """Extract canonical versioned NCBI assembly accession (GC[AF]_XXXXXXXXX.Y) from a filename or token."""
    name = Path(raw.strip()).name
    matches = ACCESSION_RE.findall(name)
    unique = sorted(set(matches))
    if len(unique) != 1:
        raise ValueError(f"Could not extract one unambiguous versioned GC[AF] accession from {raw!r}")
    return unique[0]


def _parse_float(raw: str, label: str, src: Path, line_no: int) -> float:
    try:
        val = float(raw)
    except ValueError as exc:
        raise ValueError(f"Invalid numeric {label} at line {line_no} in {src}: {raw!r}") from exc
    if not math.isfinite(val):
        raise ValueError(f"Non-finite {label} at line {line_no} in {src}: {raw!r}")
    return val


def _parse_optional_float(raw: str | None) -> float | None:
    if raw is None:
        return None
    text = raw.strip()
    if not text or text.lower() in {"na", "nan", "none", "-"}:
        return None
    try:
        val = float(text)
    except ValueError:
        return None
    return val if math.isfinite(val) else None


def _load_gtdb_metadata(meta_input: Path) -> tuple[dict[str, dict[str, Any]], dict[str, list[dict[str, Any]]]]:
    """Load GTDB metadata TSV(s) into accession->row and rep_accession->member_rows maps."""
    files = sorted(meta_input.rglob("*metadata*.tsv*")) if meta_input.is_dir() else [meta_input]
    files = [f for f in files if f.is_file()]
    if not files:
        raise FileNotFoundError(f"No GTDB metadata TSV files found at {meta_input}")

    by_acc: dict[str, dict[str, Any]] = {}
    by_rep: dict[str, list[dict[str, Any]]] = defaultdict(list)

    for fpath in files:
        with open_text_maybe_gz(fpath) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            required = {"accession", "gtdb_genome_representative"}
            if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
                raise ValueError(f"GTDB metadata {fpath} missing required columns: {sorted(required)}")
            for row in reader:
                acc = normalize_accession(row["accession"])
                rep = normalize_accession(row["gtdb_genome_representative"])
                taxonomy = (row.get("gtdb_taxonomy") or "").strip()
                species = next((t for t in taxonomy.split(";") if t.startswith("s__")), taxonomy)
                rec = {
                    "accession": acc,
                    "rep": rep,
                    "species": species,
                    "completeness": _parse_optional_float(row.get("checkm_completeness")),
                    "contamination": _parse_optional_float(row.get("checkm_contamination")),
                    "contig_count": int(float(row["contig_count"])) if _parse_optional_float(row.get("contig_count")) is not None else 10**9,
                }
                if acc in by_acc:
                    prev = by_acc[acc]
                    if prev != rec:
                        raise ValueError(
                            f"Conflicting GTDB metadata rows for accession '{acc}': {prev} vs {rec}"
                        )
                else:
                    by_acc[acc] = rec
                    by_rep[rep].append(rec)

    # Enforce representative referential integrity (every rep exists in metadata and maps to itself)
    for acc, rec in by_acc.items():
        rep = rec["rep"]
        if rep not in by_acc:
            raise ValueError(
                f"GTDB metadata representative '{rep}' referenced by '{acc}' is missing from metadata table"
            )
        if by_acc[rep]["rep"] != rep:
            raise ValueError(
                f"Non-canonical GTDB representative chain detected: '{acc}' -> '{rep}' -> '{by_acc[rep]['rep']}'"
            )

    return by_acc, dict(by_rep)


def _load_local_ids(path: Path | None) -> set[str]:
    if not path or not path.is_file():
        return set()
    ids: set[str] = set()
    acc_to_owners: dict[str, set[str]] = defaultdict(set)
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        # Format: either single token or tab-separated "owner_id\talias1\talias2..."
        tokens = [t.strip() for t in line.split("\t") if t.strip()]
        owner = tokens[0]
        owner_accs: set[str] = set()
        for tok in tokens:
            ids.add(tok)
            found = sorted(set(ACCESSION_RE.findall(Path(tok).name)))
            if len(found) > 1:
                raise ValueError(
                    f"Ambiguous multiple GTDB/NCBI accessions {found} embedded in local genome identifier {tok!r}"
                )
            if len(found) == 1:
                owner_accs.add(found[0])
        if len(owner_accs) > 1:
            raise ValueError(
                f"Local genome '{owner}' has conflicting GTDB/NCBI accession aliases: {sorted(owner_accs)}"
            )
        for acc in owner_accs:
            acc_to_owners[acc].add(owner)
            ids.add(acc)
    for acc, owners in sorted(acc_to_owners.items()):
        if len(owners) > 1:
            raise ValueError(
                f"Ambiguous local crosswalk: multiple distinct local genomes "
                f"{sorted(owners)} map to GTDB accession '{acc}'"
            )
    return ids


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Aggregate per-sample Sylph GTDB screening reports into selected accessions."
    )
    parser.add_argument("--screens_dir", required=True, help="Directory of per-sample <sample_id>.sylph.tsv files")
    parser.add_argument("--gtdb_metadata", type=str, default=None, help="Optional GTDB metadata TSV[.gz] or directory")
    parser.add_argument("--strain_mode", choices=("representatives", "conspecific"), default="representatives")
    parser.add_argument("--max_strains_per_species", type=int, default=5)
    parser.add_argument("--min_completeness", type=float, default=90.0)
    parser.add_argument("--max_contamination", type=float, default=5.0)
    parser.add_argument("--min_ani", type=float, default=95.0)
    parser.add_argument("--min_abundance", type=float, default=0.0)
    parser.add_argument("--min_samples", type=int, default=1)
    parser.add_argument("--max_species", type=int, default=0)
    parser.add_argument("--local_genome_ids", type=str, default=None, help="Optional newline list of local genome IDs")
    parser.add_argument("--dedup_policy", choices=("prefer_local", "error"), default="prefer_local")
    parser.add_argument("--allow_empty", action="store_true", help="Allow 0 detected species when local/MGnify genomes exist")
    parser.add_argument("-o", "--outdir", required=True, help="Output directory")
    args = parser.parse_args(argv)

    if args.strain_mode == "conspecific" and not args.gtdb_metadata:
        raise ValueError("--gtdb_metadata is required when --strain_mode conspecific")
    if not (0.0 <= args.min_ani <= 100.0):
        raise ValueError(f"--min_ani must be in [0, 100], got {args.min_ani}")
    if not (0.0 <= args.min_abundance <= 100.0):
        raise ValueError(f"--min_abundance must be in [0, 100], got {args.min_abundance}")
    if args.min_samples < 1:
        raise ValueError(f"--min_samples must be >= 1, got {args.min_samples}")
    if args.max_species < 0:
        raise ValueError(f"--max_species must be >= 0, got {args.max_species}")
    if args.max_strains_per_species < 0:
        raise ValueError(f"--max_strains_per_species must be >= 0, got {args.max_strains_per_species}")
    if not (0.0 <= args.min_completeness <= 100.0):
        raise ValueError(f"--min_completeness must be in [0, 100], got {args.min_completeness}")
    if not (0.0 <= args.max_contamination <= 100.0):
        raise ValueError(f"--max_contamination must be in [0, 100], got {args.max_contamination}")

    screens_dir = Path(args.screens_dir)
    screen_files = sorted(screens_dir.glob("*.sylph.tsv"))
    if not screen_files:
        raise FileNotFoundError(f"No *.sylph.tsv files found in {screens_dir}")

    meta_by_acc, meta_by_rep = (
        _load_gtdb_metadata(Path(args.gtdb_metadata)) if args.gtdb_metadata else ({}, {})
    )
    local_ids = _load_local_ids(Path(args.local_genome_ids)) if args.local_genome_ids else set()

    # Collapse per-(representative, sample) BEFORE min_abundance / min_samples / max_species filtering:
    # sum Taxonomic_abundance across conspecific hits in the same sample and take max(Adjusted_ANI).
    rep_samples: dict[str, set[str]] = defaultdict(set)
    rep_max_abund: dict[str, float] = defaultdict(float)
    rep_max_ani: dict[str, float] = defaultdict(float)

    for sfile in screen_files:
        sample_id = sfile.name[:-len(".sylph.tsv")] if sfile.name.endswith(".sylph.tsv") else sfile.stem
        per_sample_abund: dict[str, float] = defaultdict(float)
        per_sample_ani: dict[str, float] = defaultdict(float)
        with open_text_maybe_gz(sfile) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            if not reader.fieldnames or not {"Genome_file", "Taxonomic_abundance", "Adjusted_ANI"}.issubset(set(reader.fieldnames)):
                raise ValueError(f"Malformed Sylph screen report {sfile}: missing required columns")
            for line_no, row in enumerate(reader, start=2):
                genome_file = (row.get("Genome_file") or "").strip()
                if not genome_file:
                    raise ValueError(f"Blank Genome_file at line {line_no} in Sylph screen report {sfile}")
                abund = _parse_float(row["Taxonomic_abundance"], "Taxonomic_abundance", sfile, line_no)
                ani = _parse_float(row["Adjusted_ANI"], "Adjusted_ANI", sfile, line_no)
                if not (0.0 <= abund <= 100.0):
                    raise ValueError(
                        f"Out-of-range Taxonomic_abundance {abund} at line {line_no} in {sfile} (expected 0..100)"
                    )
                if not (0.0 <= ani <= 100.0):
                    raise ValueError(
                        f"Out-of-range Adjusted_ANI {ani} at line {line_no} in {sfile} (expected 0..100)"
                    )
                acc = normalize_accession(genome_file)
                if args.gtdb_metadata and acc not in meta_by_acc:
                    raise ValueError(
                        f"Screened accession '{acc}' in {sfile} is missing from --gtdb_metadata; "
                        f"ensure --gtdb_metadata matches the GTDB release of --gtdb_syldb"
                    )
                if ani < args.min_ani:
                    continue
                rep = meta_by_acc[acc]["rep"] if acc in meta_by_acc else acc
                per_sample_abund[rep] += abund
                per_sample_ani[rep] = max(per_sample_ani[rep], ani)

        for rep, total_abund in per_sample_abund.items():
            if total_abund < args.min_abundance:
                continue
            rep_samples[rep].add(sample_id)
            rep_max_abund[rep] = max(rep_max_abund[rep], total_abund)
            rep_max_ani[rep] = max(rep_max_ani[rep], per_sample_ani[rep])

    # Apply min_samples filter and optional max_species cap deterministically
    passing_reps = [rep for rep, samples in rep_samples.items() if len(samples) >= args.min_samples]
    passing_reps.sort(key=lambda r: (-len(rep_samples[r]), -rep_max_abund[r], r))
    truncated = False
    if args.max_species > 0 and len(passing_reps) > args.max_species:
        sys.stderr.write(
            f"[collect-gtdb-hits] WARNING: Capping {len(passing_reps)} detected species to --max_species {args.max_species}\n"
        )
        selected_reps = set(passing_reps[: args.max_species])
        truncated = True
    else:
        selected_reps = set(passing_reps)

    if not selected_reps and not args.allow_empty:
        raise RuntimeError(
            f"0 GTDB species detected across {len(screen_files)} samples passing thresholds "
            f"(min_ani={args.min_ani}, min_abundance={args.min_abundance}, min_samples={args.min_samples})"
        )

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Write cohort_screen_summary.tsv
    with (outdir / "cohort_screen_summary.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["ncbi_accession", "gtdb_species", "n_samples_detected", "max_tax_abundance", "max_ani", "selected"])
        for rep in sorted(rep_samples.keys()):
            sp = meta_by_acc[rep]["species"] if rep in meta_by_acc else ""
            w.writerow([
                rep,
                sp,
                len(rep_samples[rep]),
                f"{rep_max_abund[rep]:.6f}",
                f"{rep_max_ani[rep]:.4f}",
                "true" if rep in selected_reps else "false",
            ])

    # Build final candidate accession list (representatives or conspecific strain expansion)
    candidates: dict[str, tuple[str, bool]] = {}  # acc -> (species, is_rep)
    for rep in sorted(selected_reps):
        sp = meta_by_acc[rep]["species"] if rep in meta_by_acc else ""
        candidates[rep] = (sp, True)
        if args.strain_mode == "conspecific":
            members = [
                m for m in meta_by_rep.get(rep, [])
                if m["accession"] != rep
                and m["completeness"] is not None
                and m["contamination"] is not None
                and m["completeness"] >= args.min_completeness
                and m["contamination"] <= args.max_contamination
            ]
            members.sort(key=lambda m: (-m["completeness"], m["contamination"], m["contig_count"], m["accession"]))
            limit = (args.max_strains_per_species - 1) if args.max_strains_per_species > 0 else len(members)
            for m in members[: max(0, limit)]:
                candidates.setdefault(m["accession"], (m["species"], False))

    # Deduplicate against local genomes
    deduplicated: list[str] = []
    final_selected: list[tuple[str, str, bool]] = []
    for acc in sorted(candidates.keys()):
        sp, is_rep = candidates[acc]
        if acc in local_ids:
            if args.dedup_policy == "error":
                raise ValueError(
                    f"GTDB accession '{acc}' collides with an existing local/MGnify genome under --prefilter_dedup_policy error"
                )
            deduplicated.append(acc)
        else:
            final_selected.append((acc, sp, is_rep))

    with (outdir / "selected_accessions.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["accession", "gtdb_species", "is_representative"])
        for acc, sp, is_rep in final_selected:
            w.writerow([acc, sp, "true" if is_rep else "false"])

    with (outdir / "deduplicated_accessions.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["accession", "reason"])
        for acc in deduplicated:
            w.writerow([acc, "prefer_local"])

    stats = {
        "n_samples_screened": len(screen_files),
        "n_species_detected": len(selected_reps),
        "strain_mode": args.strain_mode,
        "within_sample_collapse": "sum_abundance_max_ani",
        "truncated_by_max_species": truncated,
        "min_ani": args.min_ani,
        "min_abundance": args.min_abundance,
        "min_samples": args.min_samples,
        "max_species": args.max_species,
        "max_strains_per_species": args.max_strains_per_species,
        "min_completeness": args.min_completeness,
        "max_contamination": args.max_contamination,
        "dedup_policy": args.dedup_policy,
        "deduplicated_local": len(deduplicated),
        "selected": len(final_selected),
    }
    (outdir / "selection_stats.json").write_text(json.dumps(stats, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
