#!/usr/bin/env python3
"""Deterministic synthetic fixture builder & verifier for real-binary CI smoke and benchmarks.

Generates:
  - N conspecific bacterial-like genomes (~60 kb each, ~40 clean ORFs with Shine-Dalgarno
    motifs) that Pyrodigal predicts reliably, Skani clusters into 1 species cluster, and
    Sylph sketches with ~300 sampled k-mers (well above --min-number-kmers 50 at c=200).
  - A valid 500-profile HMMER3 KOfam database built with real `hmmbuild` (4 target profiles
    for KEGG module M00008: K00036, K01057, K01690, K01625 + 496 valid decoy profiles so
    VERIFY_KOFAM_DB and KOfamScan `exec_annotation` run authentically offline).
  - Paired-end 150 bp reads (.fastq.gz) tiled from the genomes + samplesheet.csv.

Can also verify completed Nextflow `--mode all` outputs via `--verify_outdir`.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

# Standard bacterial genetic code (sense codons only — no stop codons TAA/TAG/TGA)
CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "CAT": "H", "CAC": "H",
    "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D",
    "GAA": "E", "GAG": "E", "TGT": "C", "TGC": "C",
    "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R",
    "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R",
    "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G",
    "GGG": "G",
}
SENSE_CODONS = sorted(CODON_TABLE.keys())
AA_TO_CODONS: dict[str, list[str]] = {}
for _c, _aa in CODON_TABLE.items():
    AA_TO_CODONS.setdefault(_aa, []).append(_c)

TARGET_KOS = ["K00036", "K01057", "K01690", "K01625"]  # Exact 4 steps of KEGG M00008
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def translate(dna: str) -> str:
    return "".join(CODON_TABLE[dna[i : i + 3]] for i in range(0, len(dna) - 3, 3))


def make_orf(rng: random.Random, n_codons: int = 460) -> str:
    body = [rng.choice(SENSE_CODONS) for _ in range(n_codons - 2)]
    return "ATG" + "".join(body) + "TAA"


def mutate_orf_synonymous(orf: str, rng: random.Random, n_muts: int = 6) -> str:
    codons = [orf[i : i + 3] for i in range(0, len(orf), 3)]
    positions = rng.sample(range(1, len(codons) - 1), min(n_muts, len(codons) - 2))
    for pos in positions:
        aa = CODON_TABLE[codons[pos]]
        alts = [c for c in AA_TO_CODONS[aa] if c != codons[pos]]
        if alts:
            codons[pos] = rng.choice(alts)
    return "".join(codons)


def make_spacer(rng: random.Random, length: int = 96) -> str:
    # Include Shine-Dalgarno motif AGGAGG 7 bp upstream of next ATG
    prefix = "".join(rng.choice("ACGT") for _ in range(length - 13))
    return prefix + "AGGAGG" + "AATATAT"


def build_synthetic_genomes(
    genomes_dir: Path,
    *,
    num_genomes: int = 2,
    num_orfs: int = 40,
    seed: int = 42,
) -> tuple[dict[str, str], dict[str, str]]:
    """Create N conspecific ~60 kb genomes sharing most exact proteins.

    Returns (genome_id -> dna_seq, ko_id -> canonical_aa_seq).
    """
    rng = random.Random(seed)
    genomes_dir.mkdir(parents=True, exist_ok=True)

    # Core shared ORFs (indices 0..num_orfs-5); first 4 are the 4 M00008 target enzymes
    n_shared = max(len(TARGET_KOS) + 4, num_orfs - 4)
    shared_orfs = [make_orf(rng, n_codons=460) for _ in range(n_shared)]
    ko_proteins = {ko: translate(shared_orfs[i]) for i, ko in enumerate(TARGET_KOS)}

    genome_seqs: dict[str, str] = {}
    for g_idx in range(num_genomes):
        gid = f"strain_{g_idx + 1:03d}"
        # Keep >=90% exact proteins identical across strains; add 4 strain-specific ORFs
        # and a few synonymous mutations on non-target ORFs so Skani sees ~98-99% ANI.
        orfs = list(shared_orfs)
        if g_idx > 0:
            for k in range(len(TARGET_KOS), min(len(TARGET_KOS) + 6, len(orfs))):
                orfs[k] = mutate_orf_synonymous(orfs[k], rng, n_muts=8)
        strain_orfs = [make_orf(rng, n_codons=440) for _ in range(num_orfs - n_shared)]
        all_orfs = orfs + strain_orfs

        chunks = ["".join(rng.choice("ACGT") for _ in range(120))]
        for orf in all_orfs:
            chunks.append(make_spacer(rng, 96))
            chunks.append(orf)
        chunks.append("".join(rng.choice("ACGT") for _ in range(120)))
        seq = "".join(chunks)
        genome_seqs[gid] = seq

        fna_path = genomes_dir / f"{gid}.fna"
        with open(fna_path, "w", encoding="utf-8") as fh:
            fh.write(f">{gid}_contig1\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")

    return genome_seqs, ko_proteins


def _build_hmm_from_protein(hmmbuild: str, name: str, aa_seq: str, out_hmm: Path) -> None:
    tmp_msa = out_hmm.with_suffix(".sto")
    # Build a clean 3-sequence aligned MSA (2 minor point substitutions so hmmbuild produces strong bit scores)
    aa_list = list(aa_seq)
    v2 = list(aa_list)
    v3 = list(aa_list)
    if len(aa_list) > 20:
        v2[10] = "A" if v2[10] != "A" else "G"
        v3[-10] = "L" if v3[-10] != "L" else "V"
    msa_text = (
        "# STOCKHOLM 1.0\n"
        f"seq1 {aa_seq}\n"
        f"seq2 {''.join(v2)}\n"
        f"seq3 {''.join(v3)}\n"
        "//\n"
    )
    tmp_msa.write_text(msa_text, encoding="utf-8")
    subprocess.run(
        [hmmbuild, "--amino", "-n", name, str(out_hmm), str(tmp_msa)],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        text=True,
    )
    tmp_msa.unlink()


def build_synthetic_kofam_db(
    kofam_dir: Path,
    ko_proteins: dict[str, str],
    *,
    total_profiles: int = 500,
    seed: int = 123,
) -> None:
    """Build a valid 500-profile HMMER3 KOfam database offline using real `hmmbuild`."""
    hmmbuild = shutil.which("hmmbuild")
    if not hmmbuild:
        raise FileNotFoundError(
            "hmmbuild executable not found on PATH (run inside envs/build.yml environment)"
        )
    profiles_dir = kofam_dir / "profiles"
    profiles_dir.mkdir(parents=True, exist_ok=True)

    ko_rows: list[tuple[str, str, str]] = []
    # 1) Build the 4 real M00008 target HMMs
    for ko, aa_seq in ko_proteins.items():
        _build_hmm_from_protein(hmmbuild, ko, aa_seq, profiles_dir / f"{ko}.hmm")
        ko_rows.append((ko, "50.00", f"Synthetic M00008 enzyme {ko}"))

    # 2) Build 1 compact decoy HMM template from an unrelated protein, then clone with unique NAMEs
    rng = random.Random(seed)
    decoy_aa = "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(90))
    decoy_template = profiles_dir / "_decoy_template.hmm"
    _build_hmm_from_protein(hmmbuild, "DECOY_TEMPLATE", decoy_aa, decoy_template)
    template_text = decoy_template.read_text(encoding="utf-8")
    decoy_template.unlink()

    n_decoys = max(0, total_profiles - len(ko_proteins))
    for idx in range(1, n_decoys + 1):
        dk = f"K{90000 + idx:05d}"
        hmm_text = template_text.replace("NAME  DECOY_TEMPLATE", f"NAME  {dk}", 1)
        (profiles_dir / f"{dk}.hmm").write_text(hmm_text, encoding="utf-8")
        ko_rows.append((dk, "9999.00", f"Synthetic decoy profile {dk}"))

    ko_list_path = kofam_dir / "ko_list"
    with open(ko_list_path, "w", encoding="utf-8") as fh:
        fh.write(
            "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre/pos\tdefinition\n"
        )
        for ko, thresh, desc in ko_rows:
            fh.write(f"{ko}\t{thresh}\tfull\tprokaryote\t0.990000\t3\t3\t460\t460\t2.50\t0.590\t{desc}\n")


def build_synthetic_reads(
    reads_dir: Path,
    samplesheet_path: Path,
    genome_seqs: dict[str, str],
    *,
    num_samples: int = 2,
    pairs_per_genome: int = 4000,
    read_len: int = 150,
    insert_size: int = 320,
    seed: int = 77,
) -> None:
    """Generate paired-end 150 bp .fastq.gz reads tiled across synthetic genomes."""
    rng = random.Random(seed)
    reads_dir.mkdir(parents=True, exist_ok=True)
    qual = "I" * read_len
    gids = sorted(genome_seqs.keys())

    rows: list[tuple[str, str, str]] = []
    for s_idx in range(num_samples):
        sid = f"sample_{s_idx + 1}"
        r1_path = reads_dir / f"{sid}_R1.fastq.gz"
        r2_path = reads_dir / f"{sid}_R2.fastq.gz"
        read_counter = 0
        with gzip.open(r1_path, "wt", encoding="utf-8") as f1, gzip.open(
            r2_path, "wt", encoding="utf-8"
        ) as f2:
            for gid in gids:
                seq = genome_seqs[gid]
                max_start = len(seq) - insert_size - 1
                for _ in range(pairs_per_genome):
                    pos = rng.randint(0, max_start)
                    frag = seq[pos : pos + insert_size]
                    r1_seq = frag[:read_len]
                    r2_seq = revcomp(frag[-read_len:])
                    read_counter += 1
                    rid = f"{sid}_{read_counter}"
                    f1.write(f"@{rid}/1\n{r1_seq}\n+\n{qual}\n")
                    f2.write(f"@{rid}/2\n{r2_seq}\n+\n{qual}\n")
        rows.append((sid, str(r1_path.resolve()), str(r2_path.resolve())))

    with open(samplesheet_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["sample_id", "fastq_1", "fastq_2"])
        writer.writerows(rows)


def verify_smoke_outputs(outdir: Path, expected_samples: list[str]) -> None:
    """Assert real-binary end-to-end outputs meet expected schema, provenance, and integrity contracts."""
    import hashlib
    import tempfile
    import numpy as np
    import xarray as xr

    idx_dir = outdir / "build" / "tethys" / "index"
    cfg = json.loads((idx_dir / "config.json").read_text(encoding="utf-8"))
    assert cfg.get("pathway_engine") == "kegg-pathways-completeness", cfg
    assert cfg.get("pathway_db_source") in {"packaged", "local"}, cfg
    assert cfg.get("contains_pathways") is True, cfg
    assert cfg.get("cds_indexing_mode") == "all_cds", cfg
    assert cfg.get("number_of_unannotated_genes", 0) > 0, cfg
    assert (idx_dir / "database" / "modules_table.tsv").is_file()
    assert not (idx_dir / "database" / "pathway_to_data.pkl.gz").exists()

    # Verify canonical manifest coverage & per-sample provenance files
    manifest_path = idx_dir / "md5hashes.json"
    assert manifest_path.is_file(), f"Missing {manifest_path}"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert "database/genomes.syldb" in manifest, "Manifest missing database/genomes.syldb"
    assert "salmon_index/seq.bin" in manifest, "Manifest missing salmon_index/seq.bin"
    assert not any(k.startswith(("logs/", "tmp/")) for k in manifest), (
        f"Manifest should exclude mutable logs/ and tmp/: {sorted(manifest)}"
    )
    manifest_sha = hashlib.sha256(manifest_path.read_bytes()).hexdigest()
    for branch in ("tax", "func"):
        for sid in expected_samples:
            prov_path = outdir / "profile" / branch / sid / "output" / "run_provenance.json"
            assert prov_path.is_file(), f"Missing {prov_path}"
            prov = json.loads(prov_path.read_text(encoding="utf-8"))
            assert prov.get("index_sha256") == manifest_sha, (prov_path, prov, manifest_sha)
            assert prov.get("detection_policy") == "legacy_gt_zero", (prov_path, prov)

    # Real-binary adversarial integrity check on a relocated copy of the generated index:
    # substituting genomes.syldb or mutating salmon_index/seq.bin MUST fail before profiling.
    repo_root = Path(__file__).resolve().parents[2]
    with tempfile.TemporaryDirectory(prefix="tethys_smoke_adv_") as tmpdir:
        tmp = Path(tmpdir)
        relocated = tmp / "relocated_index"
        shutil.copytree(idx_dir, relocated)
        dummy_r1 = tmp / "s_R1.fastq"
        dummy_r2 = tmp / "s_R2.fastq"
        dummy_r1.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
        dummy_r2.write_text("@r2\nACGT\n+\nIIII\n", encoding="utf-8")
        dummy_sketch = tmp / "reads.sylsp"
        dummy_sketch.write_bytes(b"dummy")

        # Mutate genomes.syldb (preserving manifest + expected SHA-256)
        syldb_path = relocated / "database" / "genomes.syldb"
        orig_syldb = syldb_path.read_bytes()
        syldb_path.write_bytes(orig_syldb + b"\x00")
        res_tax = subprocess.run(
            [
                sys.executable, str(repo_root / "bin" / "tethys-profile-taxonomy.py"),
                "-s", str(dummy_sketch), "-n", "adv_tax", "-d", str(relocated),
                "-o", str(tmp / "out_tax"),
                "--index_manifest_sha256", manifest_sha,
                "--write_provenance",
            ],
            env={**os.environ, "PYTHONPATH": str(repo_root)},
            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60,
        )
        assert res_tax.returncode != 0 and "MD5 mismatch" in res_tax.stdout, (
            f"Altered genomes.syldb must be rejected:\n{res_tax.stdout}"
        )
        syldb_path.write_bytes(orig_syldb)

        # Mutate salmon_index/seq.bin (preserving manifest + expected SHA-256)
        seq_bin = relocated / "salmon_index" / "seq.bin"
        seq_bin.write_bytes(seq_bin.read_bytes() + b"\x00")
        res_func = subprocess.run(
            [
                sys.executable, str(repo_root / "bin" / "tethys-profile-pathway.py"),
                "-1", str(dummy_r1), "-2", str(dummy_r2), "-n", "adv_func", "-d", str(relocated),
                "-o", str(tmp / "out_func"),
                "--index_manifest_sha256", manifest_sha,
                "--write_provenance",
            ],
            env={**os.environ, "PYTHONPATH": str(repo_root)},
            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60,
        )
        assert res_func.returncode != 0 and "MD5 mismatch" in res_func.stdout, (
            f"Altered salmon_index/seq.bin must be rejected:\n{res_func.stdout}"
        )

    artifacts = outdir / "artifacts"
    required_ncs = [
        "taxonomic_abundance.genomes.nc",
        "taxonomic_abundance.genome_clusters.nc",
        "feature.genomes.nc",
        "feature.genome_clusters.nc",
        "pathway.genomes.nc",
        "pathway.genome_clusters.nc",
    ]
    for nc_name in required_ncs:
        nc_path = artifacts / nc_name
        assert nc_path.is_file() and nc_path.stat().st_size > 0, f"Missing/empty {nc_path}"
        with xr.open_dataset(nc_path, engine="h5netcdf") as ds:
            assert sorted(ds.coords["samples"].values.tolist()) == sorted(expected_samples), (
                nc_name,
                ds.coords["samples"].values.tolist(),
            )

    with xr.open_dataset(artifacts / "taxonomic_abundance.genomes.nc", engine="h5netcdf") as ds_tax:
        for sid in expected_samples:
            sample_tax_sum = float(np.nansum(ds_tax["taxonomic_abundances"].sel(samples=sid).values))
            assert sample_tax_sum > 0.0, (
                f"Expected positive taxonomic abundance for sample '{sid}', got {sample_tax_sum}"
            )

    with xr.open_dataset(artifacts / "feature.genome_clusters.nc", engine="h5netcdf", mask_and_scale=False) as ds_feat:
        assert ds_feat["prevalence"].dtype == np.int32, ds_feat["prevalence"].dtype
        assert set(TARGET_KOS).issubset(set(ds_feat.coords["features"].values.tolist())), (
            ds_feat.coords["features"].values.tolist()
        )

    with xr.open_dataset(artifacts / "pathway.genome_clusters.nc", engine="h5netcdf") as ds_pw:
        assert "M00008" in ds_pw.coords["pathways"].values.tolist()
        for sid in expected_samples:
            cov_vals = ds_pw["coverage"].sel(samples=sid, pathways="M00008").values
            assert float(np.nanmax(cov_vals)) == 1.0, (
                f"Expected M00008 coverage 1.0 for sample '{sid}', got {cov_vals}"
            )

    # Verify default --salmon_include_mappings false emits no mapped.sam in published func outputs
    for sid in expected_samples:
        assert not (outdir / "profile" / "func" / sid / "output" / "mapped.sam").exists()

    print(
        f"[smoke-verify] OK: {len(required_ncs)} NetCDFs verified, "
        f"pathway_engine={cfg['pathway_engine']}=={cfg.get('pathway_engine_version')}, "
        f"cds_indexing_mode={cfg.get('cds_indexing_mode')}, "
        f"M00008 coverage=1.0, prevalence dtype=int32"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Build or verify a real-binary tethys-nf smoke fixture.")
    parser.add_argument("--outdir", type=Path, help="Fixture output directory (for build mode)")
    parser.add_argument("--num_genomes", type=int, default=2)
    parser.add_argument("--num_orfs", type=int, default=40)
    parser.add_argument("--num_samples", type=int, default=2)
    parser.add_argument("--pairs_per_genome", type=int, default=4000)
    parser.add_argument("--total_profiles", type=int, default=500)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--skip_kofam_db", action="store_true", help="Skip hmmbuild step (for unit tests)")
    parser.add_argument("--verify_outdir", type=Path, default=None, help="Verify a completed tethys-nf results directory")
    parser.add_argument("--expected_samples", type=str, default="sample_1,sample_2")
    args = parser.parse_args()

    if args.verify_outdir is not None:
        samples = [s.strip() for s in args.expected_samples.split(",") if s.strip()]
        verify_smoke_outputs(args.verify_outdir, samples)
        return

    if args.outdir is None:
        parser.error("Provide --outdir (to build fixture) or --verify_outdir (to verify results)")

    out = args.outdir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    genome_seqs, ko_proteins = build_synthetic_genomes(
        out / "genomes",
        num_genomes=args.num_genomes,
        num_orfs=args.num_orfs,
        seed=args.seed,
    )
    if not args.skip_kofam_db:
        build_synthetic_kofam_db(
            out / "kofam_db",
            ko_proteins,
            total_profiles=args.total_profiles,
            seed=args.seed + 100,
        )
    build_synthetic_reads(
        out / "reads",
        out / "samplesheet.csv",
        genome_seqs,
        num_samples=args.num_samples,
        pairs_per_genome=args.pairs_per_genome,
        seed=args.seed + 200,
    )
    print(
        f"[smoke-fixture] Built {args.num_genomes} genomes (~{len(next(iter(genome_seqs.values()))):,} bp each), "
        f"{args.num_samples} samples, and {args.total_profiles} HMMs under {out}"
    )


if __name__ == "__main__":
    main()
