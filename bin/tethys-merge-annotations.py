#!/usr/bin/env python3
"""Parse backend annotations, propagate optional protein clusters, verify gene ownership, and emit provenance."""

from __future__ import annotations

import argparse
import gzip
import json
from collections import defaultdict
from pathlib import Path
from typing import Any

from tethys.annotations import (
    collect_gene_inventory,
    compute_db_provenance,
    open_text_maybe_gz,
    parse_eggnog_annotations,
    parse_kofamscan_detail_tsv,
    parse_pykofamsearch_tsv,
    propagate_cluster_annotations,
)


def _load_gene_inventory(path: Path) -> dict[str, str]:
    gene_to_genome: dict[str, str] = {}
    with open_text_maybe_gz(path) as fh:
        header_seen = False
        for line_no, raw in enumerate(fh, start=1):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if not header_seen and parts[:2] == ["id_genome", "id_gene"]:
                header_seen = True
                continue
            header_seen = True
            if len(parts) < 2:
                raise ValueError(f"Malformed gene_inventory row at line {line_no} in {path}")
            gid, gene_id = parts[0], parts[1]
            if gene_id in gene_to_genome:
                prev = gene_to_genome[gene_id]
                raise ValueError(f"Duplicate gene ID '{gene_id}' in gene inventory ('{prev}' and '{gid}')")
            gene_to_genome[gene_id] = gid
    return gene_to_genome


def _load_protein_clusters(path: Path) -> dict[str, list[str]]:
    rep_to_members: dict[str, list[str]] = defaultdict(list)
    with open_text_maybe_gz(path) as fh:
        header_seen = False
        for line_no, raw in enumerate(fh, start=1):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if not header_seen and parts[:2] == ["rep_id", "member_id"]:
                header_seen = True
                continue
            header_seen = True
            if len(parts) < 2:
                raise ValueError(f"Malformed protein_clusters row at line {line_no} in {path}")
            rep_to_members[parts[0]].append(parts[1])
    return dict(rep_to_members)


def _report_stem(path: Path) -> str:
    name = path.name
    lower = name.lower()
    for suffix in (
        ".emapper.annotations.gz",
        ".emapper.annotations",
        ".kofam.tsv.gz",
        ".kofam.tsv",
        ".annotations.gz",
        ".annotations",
        ".tsv.gz",
        ".tsv",
    ):
        if lower.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def _faa_stem(path: Path) -> str:
    name = path.name
    lower = name.lower()
    for suffix in (".faa.gz", ".faa", ".fa.gz", ".fa", ".fasta.gz", ".fasta"):
        if lower.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def _read_path_list(list_path: str | None) -> list[Path]:
    if not list_path:
        return []
    paths: list[Path] = []
    with Path(list_path).open("r", encoding="utf-8") as fh:
        for raw in fh:
            item = raw.strip()
            if item:
                paths.append(Path(item))
    return paths


def _load_chunk_reps(path: Path) -> dict[str, set[str]]:
    chunk_to_reps: dict[str, set[str]] = defaultdict(set)
    seen_reps: dict[str, str] = {}
    with open_text_maybe_gz(path) as fh:
        header_seen = False
        for line_no, raw in enumerate(fh, start=1):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if not header_seen and parts[:2] == ["chunk_name", "rep_id"]:
                header_seen = True
                continue
            header_seen = True
            if len(parts) < 2 or not parts[0].strip() or not parts[1].strip():
                raise ValueError(f"Malformed chunk_reps row at line {line_no} in {path}")
            chunk_name, rep_id = parts[0].strip(), parts[1].strip()
            prev = seen_reps.get(rep_id)
            if prev is not None and prev != chunk_name:
                raise ValueError(
                    f"Representative '{rep_id}' listed in multiple chunks ('{prev}' and '{chunk_name}') in {path}"
                )
            seen_reps[rep_id] = chunk_name
            chunk_to_reps[chunk_name].add(rep_id)
    return dict(chunk_to_reps)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Merge and validate functional KO annotations and emit annotation_metadata.json."
    )
    parser.add_argument(
        "--backend",
        choices=("kofamscan", "pykofamsearch", "eggnog"),
        default="eggnog",
        help="De-novo annotation backend",
    )
    parser.add_argument("--annotations", nargs="*", default=[], help="De-novo backend annotation output files")
    parser.add_argument("--annotations_list", type=str, default=None, help="File listing de-novo annotation paths")
    parser.add_argument("--gene_inventory", type=str, default=None, help="Prebuilt de-novo gene_inventory.tsv[.gz]")
    parser.add_argument("--faa_files", nargs="*", default=[], help="Per-genome de-novo .faa files to build gene inventory")
    parser.add_argument("--faa_list", type=str, default=None, help="File listing per-genome de-novo .faa paths")
    parser.add_argument("--protein_clusters", type=str, default=None, help="Optional protein_clusters.tsv.gz")
    parser.add_argument("--chunk_reps", type=str, default=None, help="Optional chunk_reps.tsv mapping chunks to reps")
    parser.add_argument("--cluster_stats", type=str, default=None, help="Optional cluster_stats.json")
    parser.add_argument("--db_metadata", type=str, default=None, help="Optional precomputed DB provenance JSON")
    parser.add_argument("--kofam_dir", type=str, default=None, help="Optional read-only KOfam DB directory")
    parser.add_argument("--mgnify_annotations", type=str, default=None, help="Optional parsed mgnify_annotations.tsv.gz")
    parser.add_argument("--mgnify_gene_inventory", type=str, default=None, help="Optional MGnify gene_inventory.tsv.gz")
    parser.add_argument("--mgnify_provenance", type=str, default=None, help="Optional mgnify_provenance.json")
    parser.add_argument("--prefilter_metadata", type=str, default=None, help="Optional prefilter_metadata.json")
    parser.add_argument("--allow_mixed_annotations", action="store_true", help="Record explicit mixed-annotation override")
    parser.add_argument("--strict_report_ownership", action="store_true", help="Require exact per-genome/per-chunk report ownership")
    parser.add_argument("--full_db_checksum", action="store_true", help="Compute full SHA-256 on DB files")
    parser.add_argument("--eggnog_mode", type=str, default=None, help="Optional eggNOG mode for provenance")
    parser.add_argument("--eggnog_extra_args", type=str, default=None, help="Optional eggNOG extra args for provenance")
    parser.add_argument("--tool_version", type=str, default=None, help="Optional tool version override")
    parser.add_argument("--out_annotations", required=True, help="Output canonical annotations.tsv.gz")
    parser.add_argument("--out_metadata", required=True, help="Output annotation_metadata.json")
    parser.add_argument("--out_sources", type=str, default=None, help="Optional genome_annotation_sources.tsv output")
    args = parser.parse_args(argv)

    ann_paths = sorted(
        [Path(p) for p in args.annotations] + _read_path_list(args.annotations_list),
        key=lambda p: p.name,
    )
    faa_paths = sorted(
        [Path(p) for p in args.faa_files] + _read_path_list(args.faa_list),
        key=lambda p: p.name,
    )

    # 1. Load or build de-novo gene inventory (distinguish absent vs genuinely empty inventory!)
    has_denovo_inventory = bool(args.gene_inventory or faa_paths)
    denovo_gene_to_genome: dict[str, str] = {}
    if args.gene_inventory:
        denovo_gene_to_genome = _load_gene_inventory(Path(args.gene_inventory))
    elif faa_paths:
        denovo_gene_to_genome, _ = collect_gene_inventory(faa_paths, include_sequences=False)

    cluster_stats_data: dict[str, Any] | None = None
    if args.cluster_stats:
        cluster_stats_data = json.loads(Path(args.cluster_stats).read_text(encoding="utf-8"))

    denovo_genome_ids: set[str] = set(denovo_gene_to_genome.values()) | {_faa_stem(p) for p in faa_paths}
    if cluster_stats_data and isinstance(cluster_stats_data.get("genome_ids"), list):
        denovo_genome_ids.update(str(g) for g in cluster_stats_data["genome_ids"] if str(g))

    has_denovo = bool(has_denovo_inventory or ann_paths or denovo_genome_ids)

    # 2. Parse de-novo backend annotations (if present) and verify per-report source ownership
    final_gene_to_kos: dict[str, set[str]] = defaultdict(set)
    detected_tool_version = args.tool_version
    if has_denovo:
        parse_fn = {
            "eggnog": parse_eggnog_annotations,
            "kofamscan": parse_kofamscan_detail_tsv,
            "pykofamsearch": parse_pykofamsearch_tsv,
        }[args.backend]

        chunk_to_reps: dict[str, set[str]] | None = None
        if args.chunk_reps:
            chunk_to_reps = _load_chunk_reps(Path(args.chunk_reps))
        elif args.strict_report_ownership and args.protein_clusters:
            raise ValueError("--strict_report_ownership with --protein_clusters requires --chunk_reps")

        raw_gene_to_kos: dict[str, set[str]] = defaultdict(set)
        seen_report_keys: set[str] = set()
        for ann_file in ann_paths:
            report_key = _report_stem(ann_file)
            parsed, stats = parse_fn(ann_file)
            if not detected_tool_version and stats.get("detected_tool_version"):
                detected_tool_version = stats["detected_tool_version"]

            if chunk_to_reps is not None:
                if report_key in seen_report_keys:
                    raise ValueError(f"Duplicate annotation report for cluster chunk '{report_key}': {ann_file}")
                if report_key not in chunk_to_reps:
                    raise ValueError(
                        f"Unexpected annotation report '{ann_file.name}' (chunk '{report_key}' not in chunk_reps)"
                    )
                seen_report_keys.add(report_key)
                allowed_reps = chunk_to_reps[report_key]
                bad_hits = sorted(set(parsed.keys()) - allowed_reps)
                if bad_hits:
                    raise ValueError(
                        f"Annotation report '{ann_file.name}' contains {len(bad_hits)} gene ID(s) not belonging "
                        f"to chunk '{report_key}' (e.g. {', '.join(bad_hits[:10])})"
                    )
            elif not args.protein_clusters and denovo_genome_ids:
                if args.strict_report_ownership:
                    if report_key in seen_report_keys:
                        raise ValueError(f"Duplicate annotation report for genome '{report_key}': {ann_file}")
                    if report_key not in denovo_genome_ids:
                        raise ValueError(
                            f"Unexpected annotation report '{ann_file.name}' (genome '{report_key}' not in de-novo inputs)"
                        )
                    seen_report_keys.add(report_key)
                if report_key in denovo_genome_ids and has_denovo_inventory:
                    wrong_owner = sorted(
                        gid for gid in parsed.keys() if denovo_gene_to_genome.get(gid) != report_key
                    )
                    if wrong_owner:
                        raise ValueError(
                            f"Annotation report '{ann_file.name}' contains {len(wrong_owner)} gene ID(s) not belonging "
                            f"to genome '{report_key}' (e.g. {', '.join(wrong_owner[:10])})"
                        )

            for gene_id, kos in parsed.items():
                raw_gene_to_kos[gene_id].update(kos)

        if chunk_to_reps is not None:
            missing_chunks = sorted(set(chunk_to_reps.keys()) - seen_report_keys)
            if missing_chunks:
                raise ValueError(
                    f"Missing annotation report(s) for {len(missing_chunks)} cluster chunk(s): "
                    f"{', '.join(missing_chunks[:10])}"
                )
        elif args.strict_report_ownership and not args.protein_clusters and denovo_genome_ids:
            missing_genomes = sorted(denovo_genome_ids - seen_report_keys)
            if missing_genomes:
                raise ValueError(
                    f"Missing annotation report(s) for {len(missing_genomes)} de-novo genome(s): "
                    f"{', '.join(missing_genomes[:10])}"
                )

        if args.protein_clusters:
            rep_to_members = _load_protein_clusters(Path(args.protein_clusters))
            if chunk_to_reps is not None:
                chunk_rep_union = {rep for reps in chunk_to_reps.values() for rep in reps}
                cluster_reps = set(rep_to_members.keys())
                if chunk_rep_union != cluster_reps:
                    raise ValueError(
                        f"chunk_reps representatives ({len(chunk_rep_union)}) do not match "
                        f"protein_clusters representatives ({len(cluster_reps)})"
                    )
            inventory_set = (
                set(denovo_gene_to_genome.keys())
                if has_denovo_inventory
                else {m for members in rep_to_members.values() for m in members}
            )
            for g, ks in propagate_cluster_annotations(raw_gene_to_kos, rep_to_members, inventory_set).items():
                final_gene_to_kos[g].update(ks)
        else:
            if has_denovo_inventory:
                foreign = sorted(set(raw_gene_to_kos.keys()) - set(denovo_gene_to_genome.keys()))
                if foreign:
                    raise ValueError(
                        f"Annotation file(s) contain {len(foreign)} gene IDs absent from proteome inventory "
                        f"(e.g. {', '.join(foreign[:10])})"
                    )
            for g, ks in raw_gene_to_kos.items():
                if ks:
                    final_gene_to_kos[g].update(ks)

    # 3. Merge optional MGnify pre-annotated KOs and enforce cross-source gene ID uniqueness
    has_mgnify_inventory = bool(args.mgnify_gene_inventory)
    mgnify_gene_to_genome: dict[str, str] = {}
    has_mgnify = bool(args.mgnify_annotations or args.mgnify_provenance)
    if args.mgnify_gene_inventory:
        mgnify_gene_to_genome = _load_gene_inventory(Path(args.mgnify_gene_inventory))
        overlap_genes = sorted(set(denovo_gene_to_genome.keys()) & set(mgnify_gene_to_genome.keys()))
        if overlap_genes:
            g0 = overlap_genes[0]
            raise ValueError(
                f"Duplicate gene ID '{g0}' across de-novo genome '{denovo_gene_to_genome[g0]}' "
                f"and MGnify genome '{mgnify_gene_to_genome[g0]}' ({len(overlap_genes)} total collisions)"
            )

    if args.mgnify_annotations:
        with open_text_maybe_gz(Path(args.mgnify_annotations)) as fh:
            for idx, raw in enumerate(fh):
                line = raw.rstrip("\r\n")
                if not line.strip() or (idx == 0 and line.startswith("id_gene\t")):
                    continue
                gene_id, ko = line.split("\t")[:2]
                if has_mgnify_inventory and gene_id not in mgnify_gene_to_genome:
                    raise ValueError(f"MGnify KO gene '{gene_id}' missing from MGnify gene inventory")
                final_gene_to_kos[gene_id].add(ko)

    # 4. Write canonical sorted, deduplicated annotations.tsv.gz
    out_ann = Path(args.out_annotations)
    out_ann.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(out_ann, "wt", encoding="utf-8") as fh:
        fh.write("id_gene\tid_feature\n")
        for gene_id in sorted(final_gene_to_kos.keys()):
            for ko in sorted(final_gene_to_kos[gene_id]):
                fh.write(f"{gene_id}\t{ko}\n")

    # 5. Assemble truthful multi-source provenance metadata
    sources: list[dict[str, Any]] = []
    db_meta: dict[str, Any] = {
        "backend": "eggnog",
        "tool_version": "unknown",
        "db_version": "unknown",
        "db_checksum": "unknown",
        "db_checksum_mode": "none",
    }

    if has_denovo:
        if args.db_metadata:
            db_meta = json.loads(Path(args.db_metadata).read_text(encoding="utf-8"))
        elif args.kofam_dir and args.backend in {"kofamscan", "pykofamsearch"}:
            db_meta = compute_db_provenance(
                Path(args.kofam_dir),
                backend=args.backend,
                full_checksum=args.full_db_checksum,
                tool_version=detected_tool_version,
            )
        else:
            db_meta = {
                "backend": args.backend,
                "tool_version": detected_tool_version or "unknown",
                "db_version": "unknown",
                "db_checksum": "unknown",
                "db_checksum_mode": "none",
            }
        if detected_tool_version and db_meta.get("tool_version") in {None, "", "unknown"}:
            db_meta["tool_version"] = detected_tool_version
        denovo_source: dict[str, Any] = {
            "type": "de_novo",
            "backend": args.backend,
            "tool_version": db_meta.get("tool_version", "unknown"),
            "db_version": db_meta.get("db_version", "unknown"),
            "db_checksum": db_meta.get("db_checksum", "unknown"),
        }
        if args.backend == "eggnog":
            eggnog_mode = args.eggnog_mode or db_meta.get("mode")
            if eggnog_mode:
                denovo_source["eggnog_mode"] = eggnog_mode
            if args.eggnog_extra_args is not None:
                denovo_source["eggnog_extra_args"] = args.eggnog_extra_args
        sources.append(denovo_source)

    mgnify_meta: dict[str, Any] | None = None
    if args.mgnify_provenance:
        mgnify_meta = json.loads(Path(args.mgnify_provenance).read_text(encoding="utf-8"))
        sources.append(mgnify_meta)
        if not has_denovo:
            db_meta = {
                "backend": "eggnog",
                "tool_version": mgnify_meta.get("tool_version", "unknown"),
                "db_version": mgnify_meta.get("db_version", "unknown"),
                "db_checksum": mgnify_meta.get("db_checksum", "unavailable"),
                "db_checksum_mode": mgnify_meta.get("db_checksum_mode", "unavailable"),
            }

    is_mixed = has_denovo and has_mgnify and args.backend != "eggnog"
    if is_mixed and not args.allow_mixed_annotations:
        raise ValueError(
            f"Mixed annotation backends ({args.backend} + mgnify eggNOG) require --allow_mixed_annotations"
        )
    effective_backend = "mixed" if is_mixed else (args.backend if has_denovo else "eggnog")

    clustering_meta: dict[str, Any] = {"enabled": False}
    if has_denovo and cluster_stats_data is not None:
        clustering_meta = {k: v for k, v in cluster_stats_data.items() if k != "genome_ids"}
    elif has_denovo and args.protein_clusters:
        clustering_meta = {"enabled": True}

    metadata = {
        "annotation_backend": effective_backend,
        "annotation_provenance": {
            "backend": effective_backend,
            "tool_version": db_meta.get("tool_version", "unknown"),
            "db_version": db_meta.get("db_version", "unknown"),
            "db_checksum": db_meta.get("db_checksum", "unknown"),
            "db_checksum_mode": db_meta.get("db_checksum_mode", "none"),
            "sources": sources,
            "mixed_annotations_override": bool(is_mixed and args.allow_mixed_annotations),
            "protein_clustering": clustering_meta,
        },
    }
    if args.prefilter_metadata:
        metadata["gtdb_prefilter"] = json.loads(Path(args.prefilter_metadata).read_text(encoding="utf-8"))

    out_meta = Path(args.out_metadata)
    out_meta.parent.mkdir(parents=True, exist_ok=True)
    out_meta.write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    if args.out_sources:
        genome_sources: dict[str, tuple[str, str]] = {}
        for gid in sorted(denovo_genome_ids):
            genome_sources[gid] = ("de_novo", args.backend)
        mgnify_genome_ids = set(mgnify_gene_to_genome.values())
        if mgnify_meta and isinstance(mgnify_meta.get("genome_ids"), list):
            mgnify_genome_ids.update(str(g) for g in mgnify_meta["genome_ids"] if str(g))
        for gid in sorted(mgnify_genome_ids):
            genome_sources[gid] = ("mgnify_preannotated", "eggnog")
        out_src = Path(args.out_sources)
        out_src.parent.mkdir(parents=True, exist_ok=True)
        with out_src.open("w", encoding="utf-8") as fh:
            fh.write("id_genome\tsource\tbackend\n")
            for gid in sorted(genome_sources.keys()):
                src_type, be = genome_sources[gid]
                fh.write(f"{gid}\t{src_type}\t{be}\n")


if __name__ == "__main__":
    main()
