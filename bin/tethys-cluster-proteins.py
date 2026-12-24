#!/usr/bin/env python3
"""Pool per-genome proteomes, validate global gene ID uniqueness, and cluster/deduplicate proteins."""

from __future__ import annotations

import argparse
import gzip
import json
import math
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

from tethys.annotations import cluster_proteins_exact, collect_gene_inventory


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for seq_id, seq in records:
            fh.write(f">{seq_id}\n{seq}\n")


def _detect_mmseqs_version(mmseqs_exe: str) -> str:
    try:
        res = subprocess.run([mmseqs_exe, "version"], capture_output=True, text=True, check=True)
        out = res.stdout.strip() or res.stderr.strip()
        return out.splitlines()[0].strip() if out else "unknown"
    except Exception:
        return "unknown"


def _run_mmseqs_linclust(
    gene_to_seq: dict[str, str],
    *,
    mmseqs_exe: str,
    min_seq_id: float,
    cov: float,
    cov_mode: int,
    threads: int,
) -> tuple[dict[str, str], dict[str, list[str]], str]:
    """Run mmseqs linclust using reversible opaque IDs and enforce total partition invariant."""
    sorted_ids = sorted(gene_to_seq.keys())
    if not sorted_ids:
        return {}, {}, _detect_mmseqs_version(mmseqs_exe)

    opaque_to_orig: dict[str, str] = {}
    opaque_records: list[tuple[str, str]] = []
    for idx, orig_id in enumerate(sorted_ids, start=1):
        opaque_id = f"P{idx:08d}"
        opaque_to_orig[opaque_id] = orig_id
        opaque_records.append((opaque_id, gene_to_seq[orig_id]))

    version = _detect_mmseqs_version(mmseqs_exe)
    with tempfile.TemporaryDirectory(prefix="tethys_mmseqs_") as tmpdir:
        tmp = Path(tmpdir)
        pooled = tmp / "pooled.faa"
        seq_db = tmp / "seqDB"
        clu_db = tmp / "cluDB"
        clu_tsv = tmp / "clusters.tsv"
        work_tmp = tmp / "mmseqs_tmp"
        work_tmp.mkdir()
        _write_fasta(pooled, opaque_records)

        subprocess.run([mmseqs_exe, "createdb", str(pooled), str(seq_db)], check=True)
        subprocess.run(
            [
                mmseqs_exe,
                "linclust",
                str(seq_db),
                str(clu_db),
                str(work_tmp),
                "--min-seq-id",
                str(min_seq_id),
                "-c",
                str(cov),
                "--cov-mode",
                str(cov_mode),
                "--threads",
                str(threads),
            ],
            check=True,
        )
        subprocess.run([mmseqs_exe, "createtsv", str(seq_db), str(seq_db), str(clu_db), str(clu_tsv)], check=True)

        rep_to_members: dict[str, list[str]] = defaultdict(list)
        seen_members: set[str] = set()
        with clu_tsv.open("r", encoding="utf-8") as fh:
            for line_no, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 2:
                    raise ValueError(f"Malformed MMseqs2 cluster row at line {line_no}: {line!r}")
                rep_opaque, mem_opaque = parts[0], parts[1]
                if rep_opaque not in opaque_to_orig or mem_opaque not in opaque_to_orig:
                    raise ValueError(
                        f"Unknown opaque protein ID in MMseqs2 output at line {line_no}: {rep_opaque}, {mem_opaque}"
                    )
                rep_orig = opaque_to_orig[rep_opaque]
                mem_orig = opaque_to_orig[mem_opaque]
                if mem_orig in seen_members:
                    raise ValueError(f"MMseqs2 assigned protein '{mem_orig}' to multiple clusters")
                seen_members.add(mem_orig)
                rep_to_members[rep_orig].append(mem_orig)

    # Guarantee total partition including singletons/self rows
    if seen_members != set(sorted_ids):
        missing = sorted(set(sorted_ids) - seen_members)
        raise ValueError(
            f"MMseqs2 cluster map incomplete: {len(missing)} proteins missing (e.g. {missing[:5]})"
        )
    for rep, members in rep_to_members.items():
        if rep not in members:
            raise ValueError(f"MMseqs2 cluster map missing self-row for representative '{rep}'")
        members.sort()

    ordered_reps = sorted(rep_to_members.keys())
    rep_to_seq = {rep: gene_to_seq[rep] for rep in ordered_reps}
    ordered_map = {rep: rep_to_members[rep] for rep in ordered_reps}
    return rep_to_seq, ordered_map, version


def _write_chunks(rep_to_seq: dict[str, str], outdir: Path, chunk_size: int) -> int:
    chunks_dir = outdir / "chunks"
    chunks_dir.mkdir(parents=True, exist_ok=True)
    chunk_reps_path = outdir / "chunk_reps.tsv"
    items = [(rep, rep_to_seq[rep]) for rep in sorted(rep_to_seq.keys())]
    if not items:
        chunk_reps_path.write_text("chunk_name\trep_id\n", encoding="utf-8")
        return 0
    chunk_rows: list[tuple[str, str]] = []
    if chunk_size <= 0 or len(items) <= chunk_size:
        chunk_name = "rep_chunk_0001"
        _write_fasta(chunks_dir / f"{chunk_name}.faa", items)
        chunk_rows.extend((chunk_name, rep) for rep, _ in items)
        n_chunks = 1
    else:
        n_chunks = math.ceil(len(items) / chunk_size)
        for idx in range(n_chunks):
            chunk = items[idx * chunk_size : (idx + 1) * chunk_size]
            chunk_name = f"rep_chunk_{idx + 1:04d}"
            _write_fasta(chunks_dir / f"{chunk_name}.faa", chunk)
            chunk_rows.extend((chunk_name, rep) for rep, _ in chunk)

    with chunk_reps_path.open("w", encoding="utf-8") as fh:
        fh.write("chunk_name\trep_id\n")
        for chunk_name, rep in chunk_rows:
            fh.write(f"{chunk_name}\t{rep}\n")
    return n_chunks


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Pool per-genome .faa files, check gene ID uniqueness, and cluster/deduplicate proteins."
    )
    parser.add_argument("--faa_files", nargs="*", default=[], help="List of per-genome .faa files")
    parser.add_argument("--faa_dir", type=str, default=None, help="Directory containing per-genome .faa files")
    parser.add_argument(
        "--mode",
        choices=("linclust", "exact"),
        default="linclust",
        help="Clustering mode: 'linclust' (MMseqs2) or 'exact' (lossless normalized AA sequence deduplication)",
    )
    parser.add_argument("--min_seq_id", type=float, default=0.90, help="MMseqs2 --min-seq-id (default: 0.90)")
    parser.add_argument("--cov", type=float, default=0.80, help="MMseqs2 -c coverage (default: 0.80)")
    parser.add_argument("--cov_mode", type=int, choices=(0, 1, 2), default=0, help="MMseqs2 --cov-mode (default: 0)")
    parser.add_argument("--threads", type=int, default=1, help="Threads for MMseqs2 (default: 1)")
    parser.add_argument(
        "--chunk_size",
        type=int,
        default=0,
        help="Optional number of representative proteins per chunk FASTA (0 = single chunk)",
    )
    parser.add_argument("--mmseqs_executable", type=str, default=None, help="Path to mmseqs executable")
    parser.add_argument("-o", "--outdir", required=True, help="Output directory")
    args = parser.parse_args(argv)

    if not (0.0 < args.min_seq_id <= 1.0):
        raise ValueError(f"--min_seq_id must be in (0.0, 1.0], got {args.min_seq_id}")
    if not (0.0 < args.cov <= 1.0):
        raise ValueError(f"--cov must be in (0.0, 1.0], got {args.cov}")
    if args.chunk_size < 0:
        raise ValueError(f"--chunk_size must be >= 0, got {args.chunk_size}")

    faa_paths: list[Path] = [Path(p) for p in args.faa_files]
    if args.faa_dir:
        faa_paths.extend(sorted(Path(args.faa_dir).glob("*.faa")))
    if not faa_paths:
        raise ValueError("No .faa files provided to tethys-cluster-proteins.py")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    gene_to_genome, gene_to_seq = collect_gene_inventory(faa_paths)

    # Always write full per-genome gene inventory (annotated + unannotated)
    with gzip.open(outdir / "gene_inventory.tsv.gz", "wt", encoding="utf-8") as fh:
        fh.write("id_genome\tid_gene\n")
        for gene_id in sorted(gene_to_genome.keys()):
            fh.write(f"{gene_to_genome[gene_id]}\t{gene_id}\n")

    if args.mode == "exact":
        rep_to_seq, rep_to_members = cluster_proteins_exact(gene_to_seq)
        tool = "exact-sequence-dedup"
        tool_version = "tethys-v1.1"
        eff_min_seq_id = 1.0
        eff_cov = 1.0
        eff_cov_mode = 0
    else:
        mmseqs_exe = args.mmseqs_executable or shutil.which("mmseqs")
        if not mmseqs_exe:
            raise FileNotFoundError("mmseqs executable not found on PATH (use --mode exact or install mmseqs2)")
        rep_to_seq, rep_to_members, tool_version = _run_mmseqs_linclust(
            gene_to_seq,
            mmseqs_exe=mmseqs_exe,
            min_seq_id=args.min_seq_id,
            cov=args.cov,
            cov_mode=args.cov_mode,
            threads=args.threads,
        )
        tool = "mmseqs-linclust"
        eff_min_seq_id = args.min_seq_id
        eff_cov = args.cov
        eff_cov_mode = args.cov_mode

    with gzip.open(outdir / "protein_clusters.tsv.gz", "wt", encoding="utf-8") as fh:
        fh.write("rep_id\tmember_id\n")
        for rep in sorted(rep_to_members.keys()):
            for member in rep_to_members[rep]:
                fh.write(f"{rep}\t{member}\n")

    rep_records = [(rep, rep_to_seq[rep]) for rep in sorted(rep_to_seq.keys())]
    _write_fasta(outdir / "representatives.faa", rep_records)
    n_chunks = _write_chunks(rep_to_seq, outdir, args.chunk_size)

    genome_ids = sorted(
        {
            p.name[:-4] if p.name.lower().endswith(".faa") else p.stem
            for p in faa_paths
        }
        | set(gene_to_genome.values())
    )
    stats = {
        "enabled": True,
        "mode": args.mode,
        "tool": tool,
        "tool_version": tool_version,
        "min_seq_id": eff_min_seq_id,
        "cov": eff_cov,
        "cov_mode": eff_cov_mode,
        "input_proteins": len(gene_to_seq),
        "representative_proteins": len(rep_to_seq),
        "chunk_size": args.chunk_size,
        "n_chunks": n_chunks,
        "genome_ids": genome_ids,
    }
    (outdir / "cluster_stats.json").write_text(json.dumps(stats, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
