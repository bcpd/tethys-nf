import gzip
import hashlib
import json
import os
import pickle
import shutil
import subprocess
import sys
import tempfile
import unittest
import warnings
from importlib.util import find_spec
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

CORE_DEPS = ("pandas", "pyarrow", "xarray", "h5netcdf", "tqdm", "pyexeggutor", "kegg_pathways_completeness")


def _md5_file(path: Path) -> str:
    h = hashlib.md5()
    h.update(path.read_bytes())
    return h.hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def _write_minimal_func_sample(
    root: Path,
    sample_id: str,
    *,
    prev_df: pd.DataFrame | None = None,
    prev_bin_df: pd.DataFrame | None = None,
    prev_ratio_df: pd.DataFrame | None = None,
    feat_df: pd.DataFrame | None = None,
    path_df: pd.DataFrame | None = None,
    level: str = "genome_clusters",
    include_genomes_stub: bool = True,
) -> None:
    out = root / sample_id / "output"
    out.mkdir(parents=True, exist_ok=True)
    idx_name = "id_genome" if level == "genomes" else "id_genome_cluster"

    if feat_df is None:
        feat_df = pd.DataFrame(
            {"number_of_reads": [10.0], "tpm": [100.0]},
            index=pd.MultiIndex.from_tuples([("C1", "K00036")], names=[idx_name, "id_feature"]),
        )
    feat_df[["number_of_reads"]].to_parquet(out / f"feature_abundances.{level}.number_of_reads.parquet")
    feat_df[["tpm"]].to_parquet(out / f"feature_abundances.{level}.tpm.parquet")

    if path_df is None:
        path_df = pd.DataFrame(
            {"number_of_reads": [10.0], "tpm": [100.0], "coverage": [0.25]},
            index=pd.MultiIndex.from_tuples([("C1", "M00008")], names=[idx_name, "id_pathway"]),
        )
    path_df[["number_of_reads", "tpm"]].to_parquet(out / f"pathway_abundances.{level}.parquet")
    path_df[["coverage"]].to_parquet(out / f"pathway_abundances.{level}.coverage.parquet")

    if prev_df is None:
        prev_df = pd.DataFrame({"K00036": [1]}, index=pd.Index(["C1"], name=idx_name))
    prev_df.to_parquet(out / f"feature_prevalence.{level}.parquet")

    if prev_bin_df is None:
        prev_bin_df = (prev_df > 0).astype(int)
    prev_bin_df.to_parquet(out / f"feature_prevalence-binary.{level}.parquet")

    if level == "genome_clusters":
        if prev_ratio_df is None:
            prev_ratio_df = prev_df.astype(float) / 260.0
        prev_ratio_df.to_parquet(out / f"feature_prevalence-ratio.{level}.parquet")

    if include_genomes_stub and level == "genome_clusters":
        _write_minimal_func_sample(
            root,
            sample_id,
            level="genomes",
            include_genomes_stub=False,
        )


def _write_minimal_tax_sample(
    root: Path,
    sample_id: str,
    *,
    genomes: dict[str, float] | None = None,
    clusters: dict[str, float] | None = None,
) -> None:
    out = root / sample_id / "output"
    out.mkdir(parents=True, exist_ok=True)
    if genomes is None:
        genomes = {"G1": 100.0}
    if clusters is None:
        clusters = {"C1": 100.0}

    df_g = pd.DataFrame(
        {"abundance": pd.Series(list(genomes.values()), dtype=float).values},
        index=pd.Index(list(genomes.keys()), name="id_genome", dtype=object),
    )
    df_g.to_parquet(out / "taxonomic_abundance.genomes.parquet")
    df_g.to_parquet(out / "sequence_abundance.genomes.parquet")

    df_c = pd.DataFrame(
        {"abundance": pd.Series(list(clusters.values()), dtype=float).values},
        index=pd.Index(list(clusters.keys()), name="id_genome_cluster", dtype=object),
    )
    df_c.to_parquet(out / "taxonomic_abundance.genome_clusters.parquet")
    df_c.to_parquet(out / "sequence_abundance.genome_clusters.parquet")


@unittest.skipUnless(all(find_spec(dep) for dep in CORE_DEPS), "Core merge/profile deps required")
class TestPrevalenceDtypeAndMissingness(unittest.TestCase):
    def test_merge_prevalence_counts_no_int8_overflow(self):
        import xarray as xr
        from tethys.profile_pathway import merge_pathway_profiling_tables_as_xarray

        counts = [0, 1, 127, 128, 255, 256]
        kos = [f"K{i:05d}" for i in range(1, len(counts) + 1)]
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            prev_df = pd.DataFrame(
                [counts],
                index=pd.Index(["C_BIG"], name="id_genome_cluster"),
                columns=pd.Index(kos, name="id_feature"),
            )
            _write_minimal_func_sample(root, "S1", prev_df=prev_df, level="genome_clusters")

            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                da = merge_pathway_profiling_tables_as_xarray(
                    profiling_directory=str(root),
                    data_type="feature_prevalence",
                    level="genome_clusters",
                    fillna_with_zeros=False,
                )
            runtime_warns = [w for w in caught if issubclass(w.category, RuntimeWarning)]
            self.assertEqual(runtime_warns, [], f"Unexpected RuntimeWarnings: {runtime_warns}")
            self.assertEqual(da.dtype, np.int32)
            self.assertEqual(da.sel(samples="S1", genome_clusters="C_BIG").values.tolist(), counts)

            # Verify NetCDF round-trip preserves exact int32 counts
            nc_path = root / "feature.genome_clusters.nc"
            xr.Dataset({"prevalence": da}).to_netcdf(nc_path, engine="h5netcdf")
            with xr.open_dataset(nc_path, engine="h5netcdf") as ds:
                self.assertEqual(ds["prevalence"].dtype, np.int32)
                self.assertEqual(ds["prevalence"].sel(samples="S1", genome_clusters="C_BIG").values.tolist(), counts)

    def test_merge_prevalence_missingness_roundtrip_fill_true_and_false(self):
        import xarray as xr
        from tethys.profile_pathway import merge_pathway_profiling_tables_as_xarray

        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            # Disjoint samples: S1 has C1 with K00001=130 and K00002=0; S2 has C2 with K00001=5
            prev_s1 = pd.DataFrame(
                {"K00001": [130], "K00002": [0]},
                index=pd.Index(["C1"], name="id_genome_cluster"),
            )
            prev_s2 = pd.DataFrame(
                {"K00001": [5]},
                index=pd.Index(["C2"], name="id_genome_cluster"),
            )
            _write_minimal_func_sample(root, "S1", prev_df=prev_s1, level="genome_clusters")
            _write_minimal_func_sample(root, "S2", prev_df=prev_s2, level="genome_clusters")

            # Mode 1: fillna_with_zeros=False must NOT silently turn missing entries into 0
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                da_unfilled = merge_pathway_profiling_tables_as_xarray(
                    profiling_directory=str(root),
                    data_type="feature_prevalence",
                    level="genome_clusters",
                    fillna_with_zeros=False,
                )
            runtime_warns = [w for w in caught if issubclass(w.category, RuntimeWarning)]
            self.assertEqual(runtime_warns, [], f"Unexpected RuntimeWarnings: {runtime_warns}")

            nc_unfilled = root / "unfilled.nc"
            xr.Dataset({"prevalence": da_unfilled}).to_netcdf(nc_unfilled, engine="h5netcdf")
            with xr.open_dataset(nc_unfilled, engine="h5netcdf", mask_and_scale=True) as ds_decoded:
                # Real values preserved (including 130 and real 0)
                self.assertEqual(float(ds_decoded["prevalence"].sel(samples="S1", genome_clusters="C1", features="K00001")), 130.0)
                self.assertEqual(float(ds_decoded["prevalence"].sel(samples="S1", genome_clusters="C1", features="K00002")), 0.0)
                self.assertEqual(float(ds_decoded["prevalence"].sel(samples="S2", genome_clusters="C2", features="K00001")), 5.0)
                # Missing cells decoded as NaN (NOT silently 0!)
                self.assertTrue(np.isnan(float(ds_decoded["prevalence"].sel(samples="S1", genome_clusters="C2", features="K00001"))))
                self.assertTrue(np.isnan(float(ds_decoded["prevalence"].sel(samples="S2", genome_clusters="C1", features="K00002"))))
            with xr.open_dataset(nc_unfilled, engine="h5netcdf", mask_and_scale=False) as ds_raw:
                self.assertEqual(ds_raw["prevalence"].dtype, np.int32)
                self.assertEqual(int(ds_raw["prevalence"].sel(samples="S1", genome_clusters="C2", features="K00001")), -1)
                self.assertEqual(int(ds_raw["prevalence"].sel(samples="S1", genome_clusters="C1", features="K00002")), 0)

            # Mode 2: fillna_with_zeros=True resolves missing cells to 0 cleanly as int32
            with warnings.catch_warnings(record=True) as caught2:
                warnings.simplefilter("always")
                da_filled = merge_pathway_profiling_tables_as_xarray(
                    profiling_directory=str(root),
                    data_type="feature_prevalence",
                    level="genome_clusters",
                    fillna_with_zeros=True,
                )
            runtime_warns2 = [w for w in caught2 if issubclass(w.category, RuntimeWarning)]
            self.assertEqual(runtime_warns2, [])
            self.assertEqual(da_filled.dtype, np.int32)
            nc_filled = root / "filled.nc"
            xr.Dataset({"prevalence": da_filled}).to_netcdf(nc_filled, engine="h5netcdf")
            with xr.open_dataset(nc_filled, engine="h5netcdf", mask_and_scale=True) as ds_f:
                self.assertEqual(ds_f["prevalence"].dtype, np.int32)
                self.assertEqual(int(ds_f["prevalence"].sel(samples="S1", genome_clusters="C2", features="K00001")), 0)
                self.assertEqual(int(ds_f["prevalence"].sel(samples="S1", genome_clusters="C1", features="K00001")), 130)


@unittest.skipUnless(all(find_spec(dep) for dep in CORE_DEPS), "Core merge/profile deps required")
class TestEmptyResultHandling(unittest.TestCase):
    def test_empty_reformat_and_cluster_helpers_do_not_crash(self):
        from tethys.profile_pathway import (
            aggregate_feature_abundance_for_clusters,
            build_wide_feature_prevalence_matrix,
            reformat_feature_abundance,
            reformat_gene_abundance,
        )

        gene_to_data = {"g1": {"id_genome": "G1", "features": {"K00036"}, "id_genome_cluster": "C1"}}
        genome_to_data = {"G1": {"id_genome_cluster": "C1"}}
        df_quant = pd.DataFrame(
            {"Length": [1000], "EffectiveLength": [800], "TPM": [0.0], "NumReads": [0.0]},
            index=pd.Index(["g1"], name="Name"),
        )
        df_gene = reformat_gene_abundance(df_quant, gene_to_data)
        self.assertTrue(df_gene.empty)
        self.assertEqual(list(df_gene.index.names), ["id_genome", "id_gene"])
        self.assertEqual(list(df_gene.columns), ["number_of_reads", "tpm"])

        df_feat = reformat_feature_abundance(df_gene, gene_to_data, split_feature_abundances=True)
        self.assertTrue(df_feat.empty)
        self.assertEqual(list(df_feat.index.names), ["id_genome", "id_feature"])
        self.assertEqual(list(df_feat.columns), ["number_of_reads(scaled)", "tpm(scaled)"])

        df_prev = build_wide_feature_prevalence_matrix(df_feat, threshold=0.0)
        self.assertTrue(df_prev.empty)
        self.assertEqual(df_prev.index.name, "id_genome")
        self.assertEqual(df_prev.columns.name, "id_feature")

        df_gc = aggregate_feature_abundance_for_clusters(df_feat, genome_to_data)
        self.assertTrue(df_gc.empty)
        self.assertEqual(list(df_gc.index.names), ["id_genome_cluster", "id_feature"])

    def test_profile_pathway_zero_reads_and_zero_matched_pathways_cli(self):
        from tethys.pathway_ebi import EBI_ENGINE_NAME, get_ebi_engine_version, get_packaged_modules_table_path

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx = tmp / "idx"
            (idx / "database").mkdir(parents=True)
            salmon_dir = idx / "salmon_index"
            salmon_dir.mkdir(parents=True)
            for fn in [
                "seq.bin", "info.json", "pre_indexing.log", "ref_indexing.log",
                "ctable.bin", "refAccumLengths.bin", "mphf.bin", "versionInfo.json",
                "duplicate_clusters.tsv", "ctg_offsets.bin", "reflengths.bin",
                "pos.bin", "refseq.bin", "complete_ref_lens.bin", "rank.bin",
            ]:
                (salmon_dir / fn).write_bytes(b"x")

            gene_to_data = {"g1": {"features": {"K99999"}, "id_genome": "G1", "id_genome_cluster": "C1"}}
            genome_to_data = {"G1": {"id_genome_cluster": "C1"}}
            with gzip.open(idx / "database" / "gene_to_data.pkl.gz", "wb") as fh:
                pickle.dump(gene_to_data, fh)
            with gzip.open(idx / "database" / "genome_to_data.pkl.gz", "wb") as fh:
                pickle.dump(genome_to_data, fh)
            dst_tsv = idx / "database" / "modules_table.tsv"
            shutil.copy(get_packaged_modules_table_path(), dst_tsv)

            config = {
                "contains_pathways": True,
                "contains_genome_cluster_mapping": True,
                "pathway_engine": EBI_ENGINE_NAME,
                "pathway_engine_version": get_ebi_engine_version(),
                "pathway_db_source": "packaged",
                "pathway_db_sha256": _sha256_file(dst_tsv),
            }
            manifest = {
                "database/gene_to_data.pkl.gz": _md5_file(idx / "database" / "gene_to_data.pkl.gz"),
                "database/genome_to_data.pkl.gz": _md5_file(idx / "database" / "genome_to_data.pkl.gz"),
                "database/modules_table.tsv": _md5_file(dst_tsv),
            }
            (idx / "config.json").write_text(json.dumps(config), encoding="utf-8")
            manifest["config.json"] = _md5_file(idx / "config.json")
            (idx / "md5hashes.json").write_text(json.dumps(manifest), encoding="utf-8")

            r1 = tmp / "s_R1.fastq"
            r2 = tmp / "s_R2.fastq"
            r1.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
            r2.write_text("@r2\nACGT\n+\nIIII\n", encoding="utf-8")

            for label, num_reads in (("zero_reads", "0.0"), ("unmatched_ko", "12.0")):
                fake_salmon = tmp / f"salmon_{label}"
                fake_salmon.write_text(
                    "#!/bin/sh\n"
                    "outdir=''\n"
                    "while [ $# -gt 0 ]; do\n"
                    "  if [ \"$1\" = '--output' ]; then outdir=\"$2\"; shift 2; continue; fi\n"
                    "  shift\n"
                    "done\n"
                    "mkdir -p \"$outdir/aux_info\"\n"
                    "touch \"$outdir/aux_info/unmapped_names.txt\"\n"
                    f"printf 'Name\\tLength\\tEffectiveLength\\tTPM\\tNumReads\\ng1\\t1000\\t800\\t{num_reads}\\t{num_reads}\\n' > \"$outdir/quant.sf\"\n",
                    encoding="utf-8",
                )
                fake_salmon.chmod(0o755)
                out_dir = tmp / f"out_{label}"
                res = subprocess.run(
                    [
                        sys.executable,
                        str(REPO / "bin" / "tethys-profile-pathway.py"),
                        "-1", str(r1), "-2", str(r2), "-n", label,
                        "-d", str(idx), "-o", str(out_dir),
                        "--salmon_executable", str(fake_salmon),
                    ],
                    env={**os.environ, "PYTHONPATH": str(REPO)},
                    text=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    timeout=60,
                )
                self.assertEqual(res.returncode, 0, f"{label} failed:\n{res.stdout}")
                for fname in [
                    "gene_abundances.genomes.number_of_reads.parquet",
                    "feature_abundances.genomes.number_of_reads.parquet",
                    "feature_prevalence.genomes.parquet",
                    "feature_prevalence-binary.genomes.parquet",
                    "pathway_abundances.genomes.parquet",
                    "pathway_abundances.genomes.coverage.parquet",
                    "feature_abundances.genome_clusters.number_of_reads.parquet",
                    "feature_prevalence.genome_clusters.parquet",
                    "feature_prevalence-ratio.genome_clusters.parquet",
                    "pathway_abundances.genome_clusters.parquet",
                    "pathway_abundances.genome_clusters.coverage.parquet",
                ]:
                    self.assertTrue((out_dir / label / "output" / fname).is_file(), f"Missing {fname} for {label}")

    def test_profile_taxonomy_header_only_sylph_emits_typed_empty_parquets(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx = tmp / "idx"
            (idx / "database").mkdir(parents=True)
            (idx / "database" / "genomes.syldb").write_bytes(b"syldb")
            genome_to_data = {"G1": {"filepath": "/path/G1.fna", "id_genome_cluster": "C1"}}
            with gzip.open(idx / "database" / "genome_to_data.pkl.gz", "wb") as fh:
                pickle.dump(genome_to_data, fh)
            (idx / "config.json").write_text(json.dumps({"contains_genome_cluster_mapping": True}), encoding="utf-8")
            (idx / "md5hashes.json").write_text(
                json.dumps({
                    "config.json": _md5_file(idx / "config.json"),
                    "database/genome_to_data.pkl.gz": _md5_file(idx / "database" / "genome_to_data.pkl.gz"),
                }),
                encoding="utf-8",
            )
            sketch = tmp / "reads.sylsp"
            sketch.write_bytes(b"sketch")

            fake_sylph = tmp / "fake_sylph"
            fake_sylph.write_text(
                "#!/bin/sh\n"
                "printf 'Sample_file\\tGenome_file\\tTaxonomic_abundance\\tSequence_abundance\\n'\n",
                encoding="utf-8",
            )
            fake_sylph.chmod(0o755)

            out_dir = tmp / "tax_out"
            res = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-profile-taxonomy.py"),
                    "-s", str(sketch), "-n", "empty_sample",
                    "-d", str(idx), "-o", str(out_dir),
                    "--sylph_executable", str(fake_sylph),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=30,
            )
            self.assertEqual(res.returncode, 0, res.stdout)
            self.assertIn("Completed running tethys-profile-taxonomy", res.stdout)
            for fname, expected_idx in [
                ("taxonomic_abundance.genomes.parquet", "id_genome"),
                ("taxonomic_abundance.genome_clusters.parquet", "id_genome_cluster"),
                ("sequence_abundance.genomes.parquet", "id_genome"),
                ("sequence_abundance.genome_clusters.parquet", "id_genome_cluster"),
            ]:
                df = pd.read_parquet(out_dir / "empty_sample" / "output" / fname)
                self.assertTrue(df.empty)
                self.assertEqual(df.index.name, expected_idx)
                self.assertEqual(list(df.columns), ["abundance"])

    def test_merge_mixed_empty_and_all_empty_cohorts_preserve_sample_coordinates(self):
        import xarray as xr

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            tax_dir = tmp / "tax"
            func_dir = tmp / "func"

            # Empty sample S_EMPTY
            empty_feat_g = pd.DataFrame(
                columns=["number_of_reads", "tpm"],
                index=pd.MultiIndex.from_tuples([], names=["id_genome", "id_feature"]),
                dtype=float,
            )
            empty_path_g = pd.DataFrame(
                columns=["number_of_reads", "tpm", "coverage"],
                index=pd.MultiIndex.from_tuples([], names=["id_genome", "id_pathway"]),
                dtype=float,
            )
            empty_prev_g = pd.DataFrame(
                index=pd.Index([], name="id_genome", dtype=object),
                columns=pd.Index([], name="id_feature", dtype=object),
                dtype=int,
            )
            empty_feat_c = pd.DataFrame(
                columns=["number_of_reads", "tpm"],
                index=pd.MultiIndex.from_tuples([], names=["id_genome_cluster", "id_feature"]),
                dtype=float,
            )
            empty_path_c = pd.DataFrame(
                columns=["number_of_reads", "tpm", "coverage"],
                index=pd.MultiIndex.from_tuples([], names=["id_genome_cluster", "id_pathway"]),
                dtype=float,
            )
            empty_prev_c = pd.DataFrame(
                index=pd.Index([], name="id_genome_cluster", dtype=object),
                columns=pd.Index([], name="id_feature", dtype=object),
                dtype=int,
            )
            empty_ratio_c = pd.DataFrame(
                index=pd.Index([], name="id_genome_cluster", dtype=object),
                columns=pd.Index([], name="id_feature", dtype=object),
                dtype=float,
            )

            # 1) Mixed cohort: S_OK + S_EMPTY
            _write_minimal_tax_sample(tax_dir, "S_OK")
            _write_minimal_tax_sample(tax_dir, "S_EMPTY", genomes={}, clusters={})
            _write_minimal_func_sample(func_dir, "S_OK", level="genome_clusters")
            _write_minimal_func_sample(
                func_dir, "S_EMPTY",
                prev_df=empty_prev_g, prev_bin_df=empty_prev_g,
                feat_df=empty_feat_g, path_df=empty_path_g,
                level="genomes", include_genomes_stub=False,
            )
            _write_minimal_func_sample(
                func_dir, "S_EMPTY",
                prev_df=empty_prev_c, prev_bin_df=empty_prev_c, prev_ratio_df=empty_ratio_c,
                feat_df=empty_feat_c, path_df=empty_path_c,
                level="genome_clusters", include_genomes_stub=False,
            )

            out_mixed = tmp / "out_mixed"
            res_mixed = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-merge.py"),
                    "-t", str(tax_dir), "-p", str(func_dir), "-o", str(out_mixed),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=60,
            )
            self.assertEqual(res_mixed.returncode, 0, res_mixed.stdout)
            for nc_name in [
                "taxonomic_abundance.genomes.nc",
                "taxonomic_abundance.genome_clusters.nc",
                "feature.genomes.nc",
                "feature.genome_clusters.nc",
                "pathway.genomes.nc",
                "pathway.genome_clusters.nc",
            ]:
                with xr.open_dataset(out_mixed / nc_name, engine="h5netcdf") as ds:
                    self.assertEqual(sorted(ds.coords["samples"].values.tolist()), ["S_EMPTY", "S_OK"], nc_name)

            # 2) All-empty cohort: S_E1 + S_E2
            tax_e = tmp / "tax_all_empty"
            func_e = tmp / "func_all_empty"
            for sid in ("S_E1", "S_E2"):
                _write_minimal_tax_sample(tax_e, sid, genomes={}, clusters={})
                _write_minimal_func_sample(
                    func_e, sid,
                    prev_df=empty_prev_g, prev_bin_df=empty_prev_g,
                    feat_df=empty_feat_g, path_df=empty_path_g,
                    level="genomes", include_genomes_stub=False,
                )
                _write_minimal_func_sample(
                    func_e, sid,
                    prev_df=empty_prev_c, prev_bin_df=empty_prev_c, prev_ratio_df=empty_ratio_c,
                    feat_df=empty_feat_c, path_df=empty_path_c,
                    level="genome_clusters", include_genomes_stub=False,
                )
            out_empty = tmp / "out_all_empty"
            res_empty = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-merge.py"),
                    "-t", str(tax_e), "-p", str(func_e), "-o", str(out_empty),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=60,
            )
            self.assertEqual(res_empty.returncode, 0, res_empty.stdout)
            for nc_name in ["taxonomic_abundance.genomes.nc", "feature.genomes.nc", "pathway.genomes.nc"]:
                with xr.open_dataset(out_empty / nc_name, engine="h5netcdf") as ds:
                    self.assertEqual(sorted(ds.coords["samples"].values.tolist()), ["S_E1", "S_E2"], nc_name)


@unittest.skipUnless(all(find_spec(dep) for dep in CORE_DEPS), "Core merge/profile deps required")
class TestCliAndSubprocessSafety(unittest.TestCase):
    def test_profile_pathway_preserves_numeric_and_na_gene_ids_in_quantsf(self):
        from tethys.pathway_ebi import EBI_ENGINE_NAME, get_ebi_engine_version, get_packaged_modules_table_path

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx = tmp / "idx"
            (idx / "database").mkdir(parents=True)
            salmon_dir = idx / "salmon_index"
            salmon_dir.mkdir(parents=True)
            for fn in [
                "seq.bin", "info.json", "pre_indexing.log", "ref_indexing.log",
                "ctable.bin", "refAccumLengths.bin", "mphf.bin", "versionInfo.json",
                "duplicate_clusters.tsv", "ctg_offsets.bin", "reflengths.bin",
                "pos.bin", "refseq.bin", "complete_ref_lens.bin", "rank.bin",
            ]:
                (salmon_dir / fn).write_bytes(b"x")

            gene_to_data = {
                "00123": {"features": {"K00036"}, "id_genome": "G1", "id_genome_cluster": "C1"},
                "NA": {"features": {"K01057"}, "id_genome": "G1", "id_genome_cluster": "C1"},
                "nan": {"features": {"K01690"}, "id_genome": "G1", "id_genome_cluster": "C1"},
            }
            genome_to_data = {"G1": {"id_genome_cluster": "C1"}}
            with gzip.open(idx / "database" / "gene_to_data.pkl.gz", "wb") as fh:
                pickle.dump(gene_to_data, fh)
            with gzip.open(idx / "database" / "genome_to_data.pkl.gz", "wb") as fh:
                pickle.dump(genome_to_data, fh)
            dst_tsv = idx / "database" / "modules_table.tsv"
            shutil.copy(get_packaged_modules_table_path(), dst_tsv)

            config = {
                "contains_pathways": True,
                "contains_genome_cluster_mapping": True,
                "pathway_engine": EBI_ENGINE_NAME,
                "pathway_engine_version": get_ebi_engine_version(),
                "pathway_db_source": "packaged",
                "pathway_db_sha256": _sha256_file(dst_tsv),
            }
            manifest = {
                "database/gene_to_data.pkl.gz": _md5_file(idx / "database" / "gene_to_data.pkl.gz"),
                "database/genome_to_data.pkl.gz": _md5_file(idx / "database" / "genome_to_data.pkl.gz"),
                "database/modules_table.tsv": _md5_file(dst_tsv),
            }
            (idx / "config.json").write_text(json.dumps(config), encoding="utf-8")
            manifest["config.json"] = _md5_file(idx / "config.json")
            (idx / "md5hashes.json").write_text(json.dumps(manifest), encoding="utf-8")

            r1 = tmp / "s_R1.fastq"
            r2 = tmp / "s_R2.fastq"
            r1.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
            r2.write_text("@r2\nACGT\n+\nIIII\n", encoding="utf-8")

            fake_salmon = tmp / "fake_salmon"
            fake_salmon.write_text(
                "#!/bin/sh\n"
                "outdir=''\n"
                "while [ $# -gt 0 ]; do\n"
                "  if [ \"$1\" = '--output' ]; then outdir=\"$2\"; shift 2; continue; fi\n"
                "  shift\n"
                "done\n"
                "mkdir -p \"$outdir/aux_info\"\n"
                "touch \"$outdir/aux_info/unmapped_names.txt\"\n"
                "cat > \"$outdir/quant.sf\" <<'EOF'\n"
                "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
                "00123\t1000\t800\t100.0\t5.0\n"
                "NA\t1000\t800\t100.0\t5.0\n"
                "nan\t1000\t800\t100.0\t5.0\n"
                "EOF\n",
                encoding="utf-8",
            )
            fake_salmon.chmod(0o755)

            out_dir = tmp / "out"
            res = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "s1",
                    "-d", str(idx), "-o", str(out_dir),
                    "--salmon_executable", str(fake_salmon),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=60,
            )
            self.assertEqual(res.returncode, 0, res.stdout)
            genes = pd.read_parquet(out_dir / "s1" / "output" / "gene_abundances.genomes.number_of_reads.parquet")
            self.assertEqual(set(genes.index.get_level_values("id_gene")), {"00123", "NA", "nan"})

    def test_profile_taxonomy_propagates_sylph_nonzero_exit_and_forwards_sketch_options(self):
        from pyexeggutor import build_logger
        from tethys.profile_taxonomy import run_sylph_profiler, run_sylph_reads_sketcher

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx = tmp / "idx"
            (idx / "database").mkdir(parents=True)
            (idx / "database" / "genomes.syldb").write_bytes(b"syldb")
            reads = tmp / "reads.sylsp"
            reads.write_bytes(b"reads")
            outdir = tmp / "out"
            outdir.mkdir()
            logdir = tmp / "logs"
            logdir.mkdir()

            failing_sylph = tmp / "fail_sylph"
            failing_sylph.write_text("#!/bin/sh\necho 'boom' >&2\nexit 42\n", encoding="utf-8")
            failing_sylph.chmod(0o755)

            logger = build_logger("test_p14_sylph")
            with self.assertRaises(Exception):
                run_sylph_profiler(
                    logger=logger,
                    log_directory=str(logdir),
                    sylph_executable=str(failing_sylph),
                    n_jobs=1,
                    output_directory=str(outdir),
                    index_directory=str(idx),
                    reads=str(reads),
                    minimum_ani=95,
                    minimum_number_kmers=50,
                    minimum_count_correct=3,
                    sylph_profile_options="",
                )

            # Verify sylph_sketch_options is forwarded to sylph sketch
            r1 = tmp / "a_R1.fq"
            r2 = tmp / "a_R2.fq"
            r1.write_text("@1\nACGT\n+\nIIII\n", encoding="utf-8")
            r2.write_text("@1\nACGT\n+\nIIII\n", encoding="utf-8")
            args_dump = tmp / "sketch_args.txt"
            probe_sylph = tmp / "probe_sylph"
            probe_sylph.write_text(
                f"#!/bin/sh\nprintf '%s\\n' \"$@\" > {args_dump}\n"
                f"touch \"{outdir}/a_R1.fq.paired.sylsp\"\n",
                encoding="utf-8",
            )
            probe_sylph.chmod(0o755)
            run_sylph_reads_sketcher(
                logger=logger,
                log_directory=str(logdir),
                sylph_executable=str(probe_sylph),
                n_jobs=1,
                output_directory=str(outdir),
                forward_reads=str(r1),
                reverse_reads=str(r2),
                k=31,
                minimum_spacing=30,
                subsampling_rate=200,
                sylph_sketch_options="--sample-threads 2",
            )
            recorded = args_dump.read_text(encoding="utf-8")
            self.assertIn("--sample-threads", recorded)

    def test_index_update_with_genomes_works_without_feature_mapping_or_logger_error(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx = tmp / "idx"
            (idx / "database").mkdir(parents=True)
            (idx / "logs").mkdir(parents=True)
            (idx / "tmp").mkdir(parents=True)
            salmon_dir = idx / "salmon_index"
            salmon_dir.mkdir(parents=True)
            for fn in [
                "seq.bin", "info.json", "pre_indexing.log", "ref_indexing.log",
                "ctable.bin", "refAccumLengths.bin", "mphf.bin", "versionInfo.json",
                "duplicate_clusters.tsv", "ctg_offsets.bin", "reflengths.bin",
                "pos.bin", "refseq.bin", "complete_ref_lens.bin", "rank.bin",
            ]:
                (salmon_dir / fn).write_bytes(b"x")

            with gzip.open(idx / "database" / "gene_to_data.pkl.gz", "wb") as fh:
                pickle.dump({"g1": {"features": {"K00036"}, "id_genome": "G1", "id_genome_cluster": None}}, fh)
            with gzip.open(idx / "database" / "genome_to_data.pkl.gz", "wb") as fh:
                pickle.dump({"G1": {"id_genome_cluster": None}}, fh)
            (idx / "config.json").write_text(json.dumps({"contains_genome_filepaths": False}), encoding="utf-8")

            g_fna = tmp / "G1.fna"
            g_fna.write_text(">c1\nATGAAA\n", encoding="utf-8")
            genomes_tsv = tmp / "genomes.tsv"
            genomes_tsv.write_text(f"G1\t{g_fna}\n", encoding="utf-8")

            fake_salmon = tmp / "fake_salmon"
            fake_salmon.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            fake_salmon.chmod(0o755)
            fake_sylph = tmp / "fake_sylph"
            fake_sylph.write_text(
                "#!/bin/sh\n"
                "while [ $# -gt 0 ]; do\n"
                "  if [ \"$1\" = '-o' ]; then touch \"$2.syldb\"; shift 2; continue; fi\n"
                "  shift\n"
                "done\n",
                encoding="utf-8",
            )
            fake_sylph.chmod(0o755)

            res = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-index.py"),
                    "--update_with_genomes",
                    "-g", str(genomes_tsv),
                    "-d", str(idx),
                    "--salmon_executable", str(fake_salmon),
                    "--sylph_executable", str(fake_sylph),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=30,
            )
            self.assertEqual(res.returncode, 0, res.stdout)
            cfg = json.loads((idx / "config.json").read_text(encoding="utf-8"))
            self.assertTrue(cfg["contains_genome_filepaths"])
            self.assertTrue((idx / "database" / "genomes.syldb").is_file())


@unittest.skipUnless(all(find_spec(dep) for dep in CORE_DEPS), "Core merge/profile deps required")
class TestMergeSingleWriteAndTelemetry(unittest.TestCase):
    def test_merge_writes_each_netcdf_group_once_and_logs_dimensions(self):
        import importlib.util

        spec = importlib.util.spec_from_file_location("tethys_merge_cli", REPO / "bin" / "tethys-merge.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            tax_dir = tmp / "tax"
            func_dir = tmp / "func"
            _write_minimal_tax_sample(tax_dir, "S1")
            _write_minimal_func_sample(func_dir, "S1", level="genome_clusters")
            out_dir = tmp / "out"

            import xarray as xr
            orig_to_netcdf = xr.Dataset.to_netcdf
            write_calls = []

            def spy_to_netcdf(self_ds, path, *args, **kwargs):
                write_calls.append((Path(path).name, kwargs.get("mode", "w")))
                return orig_to_netcdf(self_ds, path, *args, **kwargs)

            with mock.patch.object(xr.Dataset, "to_netcdf", spy_to_netcdf):
                with mock.patch.object(
                    sys, "argv",
                    ["tethys-merge.py", "-t", str(tax_dir), "-p", str(func_dir), "-o", str(out_dir)],
                ):
                    mod.main()

            names = [n for n, _ in write_calls]
            modes = [m for _, m in write_calls]
            # Every NetCDF file must be written exactly ONCE in mode='w' (never appended repeatedly)
            self.assertEqual(len(names), len(set(names)), f"Duplicate writes detected: {write_calls}")
            self.assertTrue(all(m == "w" for m in modes), f"Unexpected non-'w' write modes: {write_calls}")
            self.assertEqual(
                set(names),
                {
                    "taxonomic_abundance.genomes.nc",
                    "taxonomic_abundance.genome_clusters.nc",
                    "feature.genomes.nc",
                    "feature.genome_clusters.nc",
                    "pathway.genomes.nc",
                    "pathway.genome_clusters.nc",
                },
            )


if __name__ == "__main__":
    unittest.main()
