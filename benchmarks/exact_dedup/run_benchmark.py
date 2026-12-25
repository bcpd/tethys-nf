#!/usr/bin/env python3
"""Reproducible exact-protein-deduplication benchmark harness.

Runs paired alternating fresh Nextflow `--mode all` executions comparing:
  Arm A (baseline): --cluster_proteins false
  Arm B (exact):    --cluster_proteins true --protein_clustering_mode exact

For each pair, runs fresh Nextflow executions in alternating order
(A, B, B, A, ...), parses Nextflow `-with-trace` timing/memory telemetry, and
asserts 100% lossless equivalence on:
  - gene_to_data keys, exact KO sets, and gene-to-genome ownership
  - retained/excluded genome sets and species-cluster genome partitions
  - cds.fasta.gz sequence identity per gene
  - downstream discrete profiling outputs (feature prevalence, binary prevalence,
    prevalence ratio, and pathway coverage across genomes and canonicalized clusters)
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import pickle
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import xarray as xr

REPO = Path(__file__).resolve().parents[2]


def _read_fasta_checked(gz_path: Path) -> tuple[dict[str, str], int, list[str]]:
    """Read a gzipped FASTA into (id -> seq, record_count, errors), rejecting duplicates."""
    seqs: dict[str, list[str]] = {}
    errors: list[str] = []
    record_count = 0
    current: str | None = None
    skip_current = False
    with gzip.open(gz_path, "rt", encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                record_count += 1
                tokens = line[1:].split()
                if not tokens:
                    errors.append(f"Empty FASTA header at line {line_no} in {gz_path.name}")
                    current = None
                    skip_current = True
                    continue
                header = tokens[0]
                if header in seqs:
                    errors.append(f"Duplicate CDS FASTA identifier '{header}' in {gz_path.name}")
                    current = None
                    skip_current = True
                else:
                    seqs[header] = []
                    current = header
                    skip_current = False
            elif not skip_current:
                if current is None:
                    errors.append(f"Sequence data before first FASTA header at line {line_no} in {gz_path.name}")
                else:
                    seqs[current].append(line)
    return {k: "".join(v) for k, v in seqs.items()}, record_count, errors


def _read_fasta_dict(gz_path: Path) -> dict[str, str]:
    seqs, _, errors = _read_fasta_checked(gz_path)
    if errors:
        raise ValueError("; ".join(errors))
    return seqs


def _parse_duration_seconds(raw: str) -> float:
    text = (raw or "").strip()
    if not text or text == "-":
        return 0.0
    total = 0.0
    for token in text.split():
        if token.endswith("ms"):
            total += float(token[:-2]) / 1000.0
        elif token.endswith("s"):
            total += float(token[:-1])
        elif token.endswith("m"):
            total += float(token[:-1]) * 60.0
        elif token.endswith("h"):
            total += float(token[:-1]) * 3600.0
        elif token.endswith("d"):
            total += float(token[:-1]) * 86400.0
    return total


def _parse_bytes(raw: str) -> float:
    text = (raw or "").strip()
    if not text or text == "-":
        return 0.0
    parts = text.split()
    val = float(parts[0])
    unit = parts[1].upper() if len(parts) > 1 else "B"
    scale = {
        "B": 1.0,
        "KB": 1024.0,
        "MB": 1024.0**2,
        "GB": 1024.0**3,
        "TB": 1024.0**4,
    }.get(unit, 1.0)
    return val * scale


def parse_trace_summary(trace_path: Path) -> dict[str, dict[str, float]]:
    """Aggregate per-process wall time (realtime) and peak RSS from Nextflow trace TSV."""
    by_proc: dict[str, dict[str, float]] = {}
    with open(trace_path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            raw_name = row.get("name", "")
            proc = raw_name.split(":")[-1].split()[0]
            rt = _parse_duration_seconds(row.get("realtime", "0s"))
            rss_mb = _parse_bytes(row.get("peak_rss", "0 B")) / (1024.0**2)
            rec = by_proc.setdefault(proc, {"tasks": 0, "sum_realtime_s": 0.0, "max_peak_rss_mb": 0.0})
            rec["tasks"] += 1
            rec["sum_realtime_s"] += rt
            rec["max_peak_rss_mb"] = max(rec["max_peak_rss_mb"], rss_mb)
    return by_proc


def _read_excluded_genomes(outdir: Path) -> set[str]:
    excl_path = outdir / "build/tethys/preprocess/genomes_excluded.list"
    if not excl_path.is_file():
        return set()
    return {
        line.strip()
        for line in excl_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    }


def _build_cluster_membership(
    genome_to_data: dict[str, dict],
) -> tuple[dict[str, frozenset[str]], list[str]]:
    """Map each genome_cluster ID to its frozenset of member genome IDs."""
    by_cluster: dict[str, set[str]] = {}
    errors: list[str] = []
    for gid, meta in genome_to_data.items():
        cid = meta.get("id_genome_cluster") if isinstance(meta, dict) else None
        if not cid:
            continue
        by_cluster.setdefault(str(cid), set()).add(str(gid))
    frozen = {cid: frozenset(members) for cid, members in by_cluster.items()}
    seen_sets: dict[frozenset[str], str] = {}
    for cid, members in frozen.items():
        if members in seen_sets:
            errors.append(
                f"Ambiguous duplicate cluster membership for {cid} and {seen_sets[members]}"
            )
        seen_sets[members] = cid
    return frozen, errors


def verify_lossless_equivalence(dir_a: Path, dir_b: Path) -> list[str]:
    """Compare Arm A (unclustered) vs Arm B (exact) and return list of discrepancies."""
    diffs: list[str] = []

    # 1. gene_to_data keys, KO sets, and gene->genome ownership
    with gzip.open(dir_a / "build/tethys/index/database/gene_to_data.pkl.gz", "rb") as fh:
        g2d_a = pickle.load(fh)
    with gzip.open(dir_b / "build/tethys/index/database/gene_to_data.pkl.gz", "rb") as fh:
        g2d_b = pickle.load(fh)

    if set(g2d_a.keys()) != set(g2d_b.keys()):
        diffs.append(
            f"gene_to_data keys differ: A={len(g2d_a)}, B={len(g2d_b)}, "
            f"A-B={len(set(g2d_a)-set(g2d_b))}, B-A={len(set(g2d_b)-set(g2d_a))}"
        )
    else:
        for gid in g2d_a:
            if set(g2d_a[gid]["features"]) != set(g2d_b[gid]["features"]):
                diffs.append(f"KO mismatch for gene {gid}: {g2d_a[gid]['features']} vs {g2d_b[gid]['features']}")
                break
            if g2d_a[gid]["id_genome"] != g2d_b[gid]["id_genome"]:
                diffs.append(f"Genome ownership mismatch for gene {gid}")
                break

    # 2. Retained/excluded genome sets and species-cluster membership partition
    with gzip.open(dir_a / "build/tethys/index/database/genome_to_data.pkl.gz", "rb") as fh:
        gen_a = pickle.load(fh)
    with gzip.open(dir_b / "build/tethys/index/database/genome_to_data.pkl.gz", "rb") as fh:
        gen_b = pickle.load(fh)
    if set(gen_a.keys()) != set(gen_b.keys()):
        diffs.append(f"Retained genome sets differ: {set(gen_a) ^ set(gen_b)}")

    excl_a = _read_excluded_genomes(dir_a)
    excl_b = _read_excluded_genomes(dir_b)
    if excl_a != excl_b:
        diffs.append(
            f"Excluded genome lists differ: A-B={sorted(excl_a - excl_b)}, B-A={sorted(excl_b - excl_a)}"
        )

    clusters_a, errs_a = _build_cluster_membership(gen_a)
    clusters_b, errs_b = _build_cluster_membership(gen_b)
    diffs.extend(errs_a)
    diffs.extend(errs_b)
    cluster_a_to_b: dict[str, str] | None = None
    if not errs_a and not errs_b:
        members_to_b = {members: cid_b for cid_b, members in clusters_b.items()}
        if set(clusters_a.values()) != set(clusters_b.values()):
            diffs.append(
                f"Species-cluster genome partitions differ between arms "
                f"(A has {len(clusters_a)} clusters, B has {len(clusters_b)} clusters)"
            )
        else:
            cluster_a_to_b = {
                cid_a: members_to_b[members]
                for cid_a, members in clusters_a.items()
            }

    # 3. cds.fasta.gz exact sequence identity, record counts, and duplicate-ID rejection
    cds_a, count_a, errs_cds_a = _read_fasta_checked(dir_a / "build/tethys/preprocess/cds.fasta.gz")
    cds_b, count_b, errs_cds_b = _read_fasta_checked(dir_b / "build/tethys/preprocess/cds.fasta.gz")
    for err in errs_cds_a:
        diffs.append(f"Arm A {err}")
    for err in errs_cds_b:
        diffs.append(f"Arm B {err}")
    if count_a != count_b:
        diffs.append(f"cds.fasta.gz record counts differ: A={count_a}, B={count_b}")
    if cds_a != cds_b:
        diffs.append(f"cds.fasta.gz differs: A={len(cds_a)}, B={len(cds_b)}")

    # 4. Discrete downstream profiling artifacts (exact equality on aligned coordinates)
    discrete_checks = [
        ("feature.genomes.nc", ["prevalence", "prevalence-binary"]),
        ("feature.genome_clusters.nc", ["prevalence", "prevalence-binary", "prevalence-ratio"]),
        ("pathway.genomes.nc", ["coverage"]),
        ("pathway.genome_clusters.nc", ["coverage"]),
    ]
    for nc_name, var_names in discrete_checks:
        pa = dir_a / "artifacts" / nc_name
        pb = dir_b / "artifacts" / nc_name
        if not pa.is_file() or not pb.is_file():
            diffs.append(f"Missing artifact {nc_name}: A={pa.is_file()}, B={pb.is_file()}")
            continue
        with xr.open_dataset(pa, engine="h5netcdf", mask_and_scale=False) as dsa, xr.open_dataset(
            pb, engine="h5netcdf", mask_and_scale=False
        ) as dsb:
            if set(dsa.dims) != set(dsb.dims):
                diffs.append(f"{nc_name}: dimension names differ ({set(dsa.dims)} vs {set(dsb.dims)})")
                continue

            coord_ok = True
            sel: dict[str, object] = {}
            for dim in dsa.dims:
                vals_a = dsa.coords[dim].values.tolist()
                vals_b = dsb.coords[dim].values.tolist()
                if dim == "genome_clusters":
                    if dsa.sizes[dim] != dsb.sizes[dim]:
                        diffs.append(
                            f"{nc_name}: cluster count differs ({dsa.sizes[dim]} vs {dsb.sizes[dim]})"
                        )
                        coord_ok = False
                        continue
                    if cluster_a_to_b is None:
                        diffs.append(
                            f"{nc_name}: cannot canonicalize genome_clusters due to invalid or mismatched cluster partition"
                        )
                        coord_ok = False
                        continue
                    unknown_a = [c for c in vals_a if c not in cluster_a_to_b]
                    if unknown_a:
                        diffs.append(
                            f"{nc_name}: cluster IDs in Arm A missing from genome_to_data: {unknown_a}"
                        )
                        coord_ok = False
                        continue
                    mapped_b = [cluster_a_to_b[c] for c in vals_a]
                    if set(mapped_b) != set(vals_b):
                        diffs.append(
                            f"{nc_name}: canonicalized cluster coordinate set mismatch "
                            f"(expected {sorted(set(mapped_b))}, got {sorted(set(vals_b))})"
                        )
                        coord_ok = False
                        continue
                    sel[dim] = mapped_b
                else:
                    if set(vals_a) != set(vals_b):
                        diffs.append(f"{nc_name}: coord set mismatch on {dim}")
                        coord_ok = False
                        continue
                    sel[dim] = dsa.coords[dim].values

            if not coord_ok:
                continue

            dsb_al = dsb.sel(sel)
            for var in var_names:
                if var not in dsa or var not in dsb_al:
                    diffs.append(
                        f"{nc_name}: missing variable '{var}' (A={var in dsa}, B={var in dsb_al})"
                    )
                    continue
                va = dsa[var].values
                vb = dsb_al[var].transpose(*dsa[var].dims).values
                if not np.array_equal(va, vb, equal_nan=True):
                    diffs.append(f"{nc_name}[{var}]: discrete values differ between unclustered and exact")

    return diffs


def run_single_arm(
    *,
    arm: str,
    run_dir: Path,
    profile: str,
    genomes_dir: Path,
    samplesheet: Path,
    kofam_db: Path,
    pathway_db: str,
    threads: int,
    kofam_cpus: int,
    extra_config: Path | None = None,
) -> dict:
    outdir = run_dir / "results"
    workdir = run_dir / "work"
    trace_path = run_dir / "trace.tsv"
    cmd = [
        "nextflow",
        "run",
        str(REPO / "main.nf"),
        "-profile",
        profile,
        "-ansi-log",
        "false",
    ]
    if extra_config is not None:
        cmd.extend(["-c", str(extra_config.resolve())])
    cmd.extend([
        "-w",
        str(workdir),
        "-with-trace",
        str(trace_path),
        "--mode",
        "all",
        "--genomes_dir",
        str(genomes_dir),
        "--samplesheet",
        str(samplesheet),
        "--kofam_db",
        str(kofam_db),
        "--pathway_db",
        pathway_db,
        "--skip_checkm2",
        "true",
        "--threads",
        str(threads),
        "--kofam_cpus",
        str(kofam_cpus),
        "--outdir",
        str(outdir),
    ])
    if arm == "exact":
        cmd.extend(["--cluster_proteins", "true", "--protein_clustering_mode", "exact"])
    else:
        cmd.extend(["--cluster_proteins", "false"])

    t0 = time.perf_counter()
    proc = subprocess.run(
        cmd,
        cwd=str(REPO),
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    wall_s = time.perf_counter() - t0
    (run_dir / "nextflow_stdout.log").write_text(proc.stdout, encoding="utf-8")
    if proc.returncode != 0:
        raise RuntimeError(f"Arm '{arm}' failed (rc={proc.returncode}); see {run_dir / 'nextflow_stdout.log'}\n{proc.stdout[-2000:]}")

    trace = parse_trace_summary(trace_path)
    shutil.rmtree(workdir, ignore_errors=True)
    return {
        "arm": arm,
        "outdir": str(outdir),
        "wall_s": round(wall_s, 3),
        "trace": trace,
    }


def format_markdown_report(summary: dict) -> str:
    lines = [
        "# Exact-Protein-Deduplication Benchmark Report",
        "",
        f"- **Pairs run (alternating fresh `--mode all` workflow executions):** `{summary['pairs']}`",
        f"- **Profile:** `{summary['profile']}` | **Threads:** `{summary['threads']}` | **KOfam CPUs:** `{summary['kofam_cpus']}`",
        f"- **Lossless equivalence across all pairs:** `{'PASS' if summary['lossless_all_pass'] else 'FAIL'}`",
        f"- **Median end-to-end wall time (unclustered):** `{summary['median_unclustered_s']:.2f} s`",
        f"- **Median end-to-end wall time (exact dedup):** `{summary['median_exact_s']:.2f} s`",
        f"- **Median paired end-to-end wall-time ratio (exact / unclustered):** `{summary['median_ratio']:.3f}` "
        f"(speedup: `{summary['median_speedup']:.2f}x`)",
        "",
        "## Per-Pair Results",
        "",
        "| Pair | Order | Unclustered wall (s) | Exact wall (s) | Ratio (exact/uncl) | Summed KOFAM_SCAN task time uncl (s) | Summed KOFAM_SCAN task time exact (s) | Lossless diff count |",
        "| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for idx, pair in enumerate(summary["pair_results"], start=1):
        u_kf = pair["unclustered"]["trace"].get("KOFAM_SCAN", {}).get("sum_realtime_s", 0.0)
        e_kf = pair["exact"]["trace"].get("KOFAM_SCAN", {}).get("sum_realtime_s", 0.0)
        lines.append(
            f"| {idx} | {pair['order']} | {pair['unclustered']['wall_s']:.2f} | "
            f"{pair['exact']['wall_s']:.2f} | {pair['wall_ratio']:.3f} | "
            f"{u_kf:.2f} | {e_kf:.2f} | {len(pair['lossless_diffs'])} |"
        )
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description="Run paired alternating exact-protein-deduplication benchmark.")
    parser.add_argument("--work_root", type=Path, required=True, help="Directory for benchmark runs and reports")
    parser.add_argument("--genomes_dir", type=Path, required=True)
    parser.add_argument("--samplesheet", type=Path, required=True)
    parser.add_argument("--kofam_db", type=Path, required=True)
    parser.add_argument("--pathway_db", type=str, default="packaged")
    parser.add_argument("--profile", type=str, default="conda,linux")
    parser.add_argument("--pairs", type=int, default=3, help="Number of alternating pairs (default: 3)")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--kofam_cpus", type=int, default=2)
    parser.add_argument("--extra_config", type=Path, default=None, help="Optional extra Nextflow -c config file")
    args = parser.parse_args()

    work_root = args.work_root.resolve()
    work_root.mkdir(parents=True, exist_ok=True)

    pair_results = []
    for p_idx in range(args.pairs):
        order = ("unclustered", "exact") if p_idx % 2 == 0 else ("exact", "unclustered")
        runs = {}
        for arm in order:
            run_dir = work_root / f"pair_{p_idx + 1}_{arm}"
            if run_dir.exists():
                shutil.rmtree(run_dir)
            run_dir.mkdir(parents=True)
            runs[arm] = run_single_arm(
                arm=arm,
                run_dir=run_dir,
                profile=args.profile,
                genomes_dir=args.genomes_dir.resolve(),
                samplesheet=args.samplesheet.resolve(),
                kofam_db=args.kofam_db.resolve(),
                pathway_db=args.pathway_db,
                threads=args.threads,
                kofam_cpus=args.kofam_cpus,
                extra_config=args.extra_config,
            )
        diffs = verify_lossless_equivalence(
            Path(runs["unclustered"]["outdir"]),
            Path(runs["exact"]["outdir"]),
        )
        ratio = runs["exact"]["wall_s"] / runs["unclustered"]["wall_s"] if runs["unclustered"]["wall_s"] > 0 else 1.0
        pair_results.append(
            {
                "pair": p_idx + 1,
                "order": " -> ".join(order),
                "unclustered": runs["unclustered"],
                "exact": runs["exact"],
                "wall_ratio": round(ratio, 4),
                "lossless_diffs": diffs,
            }
        )

    uncl_times = [p["unclustered"]["wall_s"] for p in pair_results]
    exact_times = [p["exact"]["wall_s"] for p in pair_results]
    ratios = [p["wall_ratio"] for p in pair_results]
    med_ratio = statistics.median(ratios)
    summary = {
        "pairs": args.pairs,
        "profile": args.profile,
        "threads": args.threads,
        "kofam_cpus": args.kofam_cpus,
        "lossless_all_pass": all(len(p["lossless_diffs"]) == 0 for p in pair_results),
        "median_unclustered_s": round(statistics.median(uncl_times), 3),
        "median_exact_s": round(statistics.median(exact_times), 3),
        "median_ratio": round(med_ratio, 4),
        "median_speedup": round(1.0 / med_ratio, 3) if med_ratio > 0 else 0.0,
        "pair_results": pair_results,
    }

    (work_root / "benchmark_report.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    md = format_markdown_report(summary)
    (work_root / "benchmark_report.md").write_text(md, encoding="utf-8")
    print(md)

    if not summary["lossless_all_pass"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
