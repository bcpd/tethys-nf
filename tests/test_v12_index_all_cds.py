import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from tethys.index import parse_feature_collection, write_sample_provenance
from tethys.profile_pathway import (
    aggregate_pathway_abundance_and_append_coverage,
    build_feature_pathway_dictionary,
    build_feature_prevalence_dictionary,
    build_wide_feature_prevalence_matrix,
    calculate_pathway_coverage,
    reformat_feature_abundance,
    reformat_gene_abundance,
)
from tethys.pathway_ebi import build_compiled_module_graphs, resolve_modules_table_path


def _has_pyfastx() -> bool:
    try:
        import pyfastx  # noqa: F401
        return True
    except ImportError:
        return False


def _can_run_nextflow() -> tuple[bool, str]:
    if not shutil.which("nextflow"):
        return False, "nextflow executable not found"
    probe = subprocess.run(
        ["nextflow", "-version"],
        env={**os.environ, "NXF_OFFLINE": "true", "NXF_DISABLE_CHECK_LATEST": "true"},
        capture_output=True,
        text=True,
        timeout=60,
    )
    if probe.returncode != 0:
        return False, probe.stderr.strip() or probe.stdout.strip()
    return True, ""


class IndexAllCdsUnitTests(unittest.TestCase):
    def test_parse_feature_collection_empty_opt_in(self):
        with self.assertRaises(ValueError):
            parse_feature_collection("[]")
        with self.assertRaises(ValueError):
            parse_feature_collection("set()")
        self.assertEqual(parse_feature_collection("[]", allow_empty=True), set())
        self.assertEqual(parse_feature_collection("()", allow_empty=True), set())
        self.assertEqual(parse_feature_collection("set()", allow_empty=True), set())
        self.assertEqual(parse_feature_collection("{'K00001'}", allow_empty=True), {"K00001"})

    def test_unannotated_cds_retained_in_gene_abundances_and_excluded_from_ko_and_pathways(self):
        gene_to_data = {
            "g1_1": {"id_genome": "g1", "id_genome_cluster": "C1", "features": {"K00036"}},
            "g1_unann": {"id_genome": "g1", "id_genome_cluster": "C1", "features": set()},
            "g2_unann_only": {"id_genome": "g2", "id_genome_cluster": "C2", "features": set()},
        }
        # TPM normalized over all 3 CDSs (500k + 300k + 200k = 1,000,000)
        df_quant = pd.DataFrame(
            {
                "NumReads": [50.0, 30.0, 20.0],
                "TPM": [500000.0, 300000.0, 200000.0],
            },
            index=pd.Index(["g1_1", "g1_unann", "g2_unann_only"], name="Name"),
        )
        df_gene = reformat_gene_abundance(df_quant, gene_to_data)
        self.assertEqual(sorted(df_gene.index.tolist()), [("g1", "g1_1"), ("g1", "g1_unann"), ("g2", "g2_unann_only")])
        self.assertAlmostEqual(float(df_gene["tpm"].sum()), 1_000_000.0)

        df_feat = reformat_feature_abundance(df_gene, gene_to_data, split_feature_abundances=True)
        self.assertEqual(df_feat.index.tolist(), [("g1", "K00036")])
        self.assertAlmostEqual(float(df_feat.loc[("g1", "K00036"), "number_of_reads(scaled)"]), 50.0)
        self.assertAlmostEqual(float(df_feat.loc[("g1", "K00036"), "tpm(scaled)"]), 500000.0)

        df_prev = build_wide_feature_prevalence_matrix(df_feat, threshold=0.0)
        self.assertEqual(list(df_prev.index), ["g1"])
        self.assertEqual(list(df_prev.columns), ["K00036"])

        pw_path, _ = resolve_modules_table_path("packaged")
        compiled = build_compiled_module_graphs(pw_path)
        f2p = build_feature_pathway_dictionary(compiled)
        g2f = build_feature_prevalence_dictionary((df_prev > 0).astype(int))
        covs = calculate_pathway_coverage(g2f, compiled)
        df_pw = aggregate_pathway_abundance_and_append_coverage(df_feat, f2p, covs)
        self.assertFalse(df_pw.empty)
        self.assertEqual(sorted(df_pw.index.get_level_values(0).unique().tolist()), ["g1"])

        # Edge case: sample with reads mapping ONLY to unannotated CDSs
        df_quant_unann_only = pd.DataFrame(
            {"NumReads": [0.0, 40.0, 10.0], "TPM": [0.0, 800000.0, 200000.0]},
            index=pd.Index(["g1_1", "g1_unann", "g2_unann_only"], name="Name"),
        )
        df_gene2 = reformat_gene_abundance(df_quant_unann_only, gene_to_data)
        self.assertEqual(len(df_gene2), 2)
        df_feat2 = reformat_feature_abundance(df_gene2, gene_to_data, split_feature_abundances=True)
        self.assertTrue(df_feat2.empty)
        df_prev2 = build_wide_feature_prevalence_matrix(df_feat2, threshold=0.0)
        self.assertTrue(df_prev2.empty)
        df_pw2 = aggregate_pathway_abundance_and_append_coverage(df_feat2, f2p, {})
        self.assertTrue(df_pw2.empty)

    def test_merge_rejects_mixed_cds_indexing_modes(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx = tmp / "index"
            idx.mkdir()
            (idx / "md5hashes.json").write_text('{"config.json": "abc"}\n', encoding="utf-8")

            tax_root = tmp / "profile" / "tax"
            func_root = tmp / "profile" / "func"
            for sid, cds_mode in (("S1", "all_cds"), ("S2", "annotated_only")):
                tout = tax_root / sid / "output"
                fout = func_root / sid / "output"
                tout.mkdir(parents=True)
                fout.mkdir(parents=True)
                pd.DataFrame({"taxonomic_abundance": [100.0]}, index=pd.Index(["g1"], name="id_genome")).to_parquet(
                    tout / "taxonomic_abundance.genomes.parquet"
                )
                pd.DataFrame({"sequence_abundance": [100.0]}, index=pd.Index(["g1"], name="id_genome")).to_parquet(
                    tout / "sequence_abundance.genomes.parquet"
                )
                pd.DataFrame(
                    {"number_of_reads": [10.0]},
                    index=pd.MultiIndex.from_tuples([("g1", "K00001")], names=["id_genome", "id_feature"]),
                ).to_parquet(fout / "feature_abundances.genomes.number_of_reads.parquet")
                write_sample_provenance(tout, idx, branch="tax")
                write_sample_provenance(fout, idx, branch="func", cds_indexing_mode=cds_mode)

            res = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-merge.py"),
                    "-t", str(tax_root),
                    "-p", str(func_root),
                    "-d", str(idx),
                    "-o", str(tmp / "artifacts"),
                    "--require_provenance",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("Mixed CDS indexing modes", res.stderr + res.stdout)

    @unittest.skipUnless(_has_pyfastx(), "pyfastx not installed in current test Python")
    def test_preprocess_cli_index_all_cds_vs_annotated_only(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            asm1 = tmp / "g1.fna"
            asm2 = tmp / "g2_zero_ko.fna"
            asm1.write_text(">c1\nATGAAACCC\n", encoding="utf-8")
            asm2.write_text(">c2\nATGGGGTTT\n", encoding="utf-8")
            ffn1 = tmp / "g1.ffn"
            ffn2 = tmp / "g2_zero_ko.ffn"
            ffn1.write_text(">g1_ann\nATGAAA\n>g1_unann\nATGCCC\n", encoding="utf-8")
            ffn2.write_text(">g2_unann\nATGGGG\n", encoding="utf-8")

            manifest = tmp / "manifest.tsv"
            manifest.write_text(
                f"g1\t{asm1}\t{ffn1}\tC1\n"
                f"g2_zero_ko\t{asm2}\t{ffn2}\tC2\n",
                encoding="utf-8",
            )
            ann = tmp / "annotations.tsv.gz"
            with gzip.open(ann, "wt", encoding="utf-8") as fh:
                fh.write("id_gene\tid_feature\ng1_ann\tK00001\n")
            meta_in = tmp / "meta.json"
            meta_in.write_text(json.dumps({"annotation_backend": "kofamscan"}), encoding="utf-8")

            out_all = tmp / "prep_all"
            subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-preprocess.py"),
                    "-i", str(manifest), "-a", str(ann), "-o", str(out_all),
                    "--annotation_format", "custom",
                    "--annotation_metadata", str(meta_in),
                    "--index_all_cds",
                ],
                check=True,
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )
            with gzip.open(out_all / "genomes.tsv.gz", "rt", encoding="utf-8") as fh:
                retained = [ln.split("\t")[0] for ln in fh if ln.strip()]
            self.assertEqual(retained, ["g1", "g2_zero_ko"])
            self.assertFalse((out_all / "genomes_excluded.list").exists())
            with gzip.open(out_all / "feature_mapping.tsv.gz", "rt", encoding="utf-8") as fh:
                fm_rows = [ln.strip().split("\t") for ln in fh if ln.strip()]
            self.assertEqual([r[0] for r in fm_rows], ["g1_ann", "g1_unann", "g2_unann"])
            self.assertEqual(parse_feature_collection(fm_rows[1][1], allow_empty=True), set())
            meta_out = json.loads((out_all / "annotation_metadata.json").read_text(encoding="utf-8"))
            self.assertEqual(meta_out["cds_indexing_mode"], "all_cds")
            prep_meta_out = json.loads((out_all / "preprocess_metadata.json").read_text(encoding="utf-8"))
            self.assertEqual(prep_meta_out["cds_indexing_mode"], "all_cds")

    def test_read_annotations_normalizes_empty_custom_collections(self):
        from tethys.utils import read_annotations

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            ann = tmp / "custom_ann.tsv"
            ann.write_text(
                "id_gene\tid_feature\n"
                "g1\tK00036\n"
                "g2\tset()\n"
                "g3\t[]\n"
                "g4\t()\n"
                "g5\t{'K00037'}\n",
                encoding="utf-8",
            )
            parsed = read_annotations(ann, format="custom")
            self.assertEqual(parsed, {"g1": {"K00036"}, "g5": {"K00037"}})

            bad_ann = tmp / "bad_ann.tsv"
            bad_ann.write_text("id_gene\tid_feature\ng1\t{'K00036': 1}\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                read_annotations(bad_ann, format="custom")

    def test_strict_merge_validates_cds_indexing_mode_against_index_config(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx = tmp / "index"
            idx.mkdir()
            (idx / "config.json").write_text(
                json.dumps({"cds_indexing_mode": "all_cds", "contains_pathways": False, "contains_genome_cluster_mapping": False}),
                encoding="utf-8",
            )
            (idx / "md5hashes.json").write_text('{"config.json": "abc"}\n', encoding="utf-8")

            def _make_profiles(sub: str, func_mode: str | None) -> tuple[Path, Path]:
                tax_root = tmp / sub / "tax"
                func_root = tmp / sub / "func"
                tout = tax_root / "S1" / "output"
                fout = func_root / "S1" / "output"
                tout.mkdir(parents=True)
                fout.mkdir(parents=True)
                pd.DataFrame({"taxonomic_abundance": [100.0]}, index=pd.Index(["g1"], name="id_genome")).to_parquet(
                    tout / "taxonomic_abundance.genomes.parquet"
                )
                pd.DataFrame({"sequence_abundance": [100.0]}, index=pd.Index(["g1"], name="id_genome")).to_parquet(
                    tout / "sequence_abundance.genomes.parquet"
                )
                pd.DataFrame(
                    {"number_of_reads": [10.0]},
                    index=pd.MultiIndex.from_tuples([("g1", "K00001")], names=["id_genome", "id_feature"]),
                ).to_parquet(fout / "feature_abundances.genomes.number_of_reads.parquet")
                pd.DataFrame(
                    {"tpm": [1e6]},
                    index=pd.MultiIndex.from_tuples([("g1", "K00001")], names=["id_genome", "id_feature"]),
                ).to_parquet(fout / "feature_abundances.genomes.tpm.parquet")
                pd.DataFrame({"K00001": [1]}, index=pd.Index(["g1"], name="id_genome")).to_parquet(
                    fout / "feature_prevalence.genomes.parquet"
                )
                pd.DataFrame({"K00001": [1]}, index=pd.Index(["g1"], name="id_genome")).to_parquet(
                    fout / "feature_prevalence-binary.genomes.parquet"
                )
                write_sample_provenance(tout, idx, branch="tax")
                write_sample_provenance(fout, idx, branch="func", cds_indexing_mode=func_mode)
                return tax_root, func_root

            def _run_merge(tax_root: Path, func_root: Path, out: Path, idx_path: Path) -> subprocess.CompletedProcess[str]:
                return subprocess.run(
                    [
                        sys.executable, str(REPO / "bin" / "tethys-merge.py"),
                        "-t", str(tax_root), "-p", str(func_root),
                        "-d", str(idx_path), "-o", str(out),
                        "--require_provenance",
                    ],
                    env={**os.environ, "PYTHONPATH": str(REPO)},
                    capture_output=True, text=True, timeout=60,
                )

            # 1) Missing functional cds_indexing_mode against mode-aware index -> REJECT
            t1, f1 = _make_profiles("missing_mode", None)
            r1 = _run_merge(t1, f1, tmp / "out1", idx)
            self.assertNotEqual(r1.returncode, 0)
            self.assertIn("requires 'cds_indexing_mode'", r1.stderr + r1.stdout)

            # 2) Unknown cds_indexing_mode -> REJECT
            t2, f2 = _make_profiles("unknown_mode", "unknown")
            r2 = _run_merge(t2, f2, tmp / "out2", idx)
            self.assertNotEqual(r2.returncode, 0)
            self.assertIn("Invalid 'cds_indexing_mode'", r2.stderr + r2.stdout)

            # 3) Uniformly wrong mode (annotated_only vs all_cds index) -> REJECT
            t3, f3 = _make_profiles("wrong_mode", "annotated_only")
            r3 = _run_merge(t3, f3, tmp / "out3", idx)
            self.assertNotEqual(r3.returncode, 0)
            self.assertIn("does not match --index_directory config.json", r3.stderr + r3.stdout)

            # 4) Matching all_cds on func (and omitted on tax) -> ACCEPT
            t4, f4 = _make_profiles("ok_mode", "all_cds")
            r4 = _run_merge(t4, f4, tmp / "out4", idx)
            self.assertEqual(r4.returncode, 0, msg=r4.stderr + r4.stdout)

            # 5) Genuine pre-1.2 index without cds_indexing_mode in config.json -> omitted func mode still ACCEPTED
            idx_legacy = tmp / "index_pre12"
            idx_legacy.mkdir()
            (idx_legacy / "config.json").write_text(
                json.dumps({"contains_pathways": False, "contains_genome_cluster_mapping": False}),
                encoding="utf-8",
            )
            (idx_legacy / "md5hashes.json").write_text('{"config.json": "abc"}\n', encoding="utf-8")
            t5, f5 = _make_profiles("legacy_ok", None)
            # Re-stamp provenance against idx_legacy
            write_sample_provenance(t5 / "S1" / "output", idx_legacy, branch="tax")
            write_sample_provenance(f5 / "S1" / "output", idx_legacy, branch="func", cds_indexing_mode=None)
            r5 = _run_merge(t5, f5, tmp / "out5", idx_legacy)
            self.assertEqual(r5.returncode, 0, msg=r5.stderr + r5.stdout)

    @unittest.skipUnless(_has_pyfastx(), "pyfastx not installed in current test Python")
    def test_preprocess_and_index_persist_all_cds_without_annotation_metadata_and_reject_contradiction(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            asm = tmp / "g1.fna"
            asm.write_text(">c1\nATGAAACCCGGG\n", encoding="utf-8")
            ffn = tmp / "g1.ffn"
            ffn.write_text(">g1_1\nATGAAA\n>g1_2\nATGCCC\n", encoding="utf-8")
            manifest = tmp / "manifest.tsv"
            manifest.write_text(f"g1\t{asm}\t{ffn}\tC1\n", encoding="utf-8")

            # 1) 100% annotated genes + --index_all_cds + NO --annotation_metadata -> config.json still records all_cds
            ann_all = tmp / "ann_all.tsv"
            ann_all.write_text("id_gene\tid_feature\ng1_1\tK00036\ng1_2\tK00036\n", encoding="utf-8")
            prep1 = tmp / "prep1"
            subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-preprocess.py"),
                    "-i", str(manifest), "-a", str(ann_all), "-o", str(prep1),
                    "--annotation_format", "custom", "--index_all_cds",
                ],
                check=True, env={**os.environ, "PYTHONPATH": str(REPO)}, capture_output=True, text=True,
            )
            self.assertEqual(
                json.loads((prep1 / "preprocess_metadata.json").read_text(encoding="utf-8"))["cds_indexing_mode"],
                "all_cds",
            )

            fake_salmon = tmp / "fake_salmon"
            fake_salmon.write_text(
                "#!/bin/sh\n"
                "idx=''\n"
                "while [ $# -gt 0 ]; do\n"
                "  if [ \"$1\" = '--index' ]; then idx=\"$2\"; shift 2; continue; fi\n"
                "  shift\n"
                "done\n"
                "mkdir -p \"$idx\"\n"
                "for f in seq.bin info.json pre_indexing.log ref_indexing.log ctable.bin refAccumLengths.bin "
                "mphf.bin versionInfo.json duplicate_clusters.tsv ctg_offsets.bin reflengths.bin pos.bin "
                "refseq.bin complete_ref_lens.bin rank.bin; do printf 'x' > \"$idx/$f\"; done\n",
                encoding="utf-8",
            )
            fake_salmon.chmod(0o755)
            fake_sylph = tmp / "fake_sylph"
            fake_sylph.write_text(
                "#!/bin/sh\n"
                "out=''\n"
                "while [ $# -gt 0 ]; do\n"
                "  if [ \"$1\" = '-o' ]; then out=\"$2\"; shift 2; continue; fi\n"
                "  shift\n"
                "done\n"
                "printf 'syldb' > \"${out}.syldb\"\n",
                encoding="utf-8",
            )
            fake_sylph.chmod(0o755)

            idx1 = tmp / "idx1"
            subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-index.py"),
                    "-f", str(prep1 / "cds.fasta.gz"),
                    "-m", str(prep1 / "feature_mapping.tsv.gz"),
                    "-g", str(prep1 / "genomes.tsv.gz"),
                    "-d", str(idx1),
                    "--pathway_database", "packaged",
                    "--salmon_executable", str(fake_salmon),
                    "--sylph_executable", str(fake_sylph),
                ],
                check=True, env={**os.environ, "PYTHONPATH": str(REPO)}, capture_output=True, text=True,
            )
            cfg1 = json.loads((idx1 / "config.json").read_text(encoding="utf-8"))
            self.assertEqual(cfg1["number_of_unannotated_genes"], 0)
            self.assertEqual(cfg1["cds_indexing_mode"], "all_cds")

            # 2) Contradictory annotated_only mode on unannotated genes MUST fail in tethys-index.py
            ann_partial = tmp / "ann_partial.tsv"
            ann_partial.write_text("id_gene\tid_feature\ng1_1\tK00036\ng1_2\tset()\n", encoding="utf-8")
            prep2 = tmp / "prep2"
            subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-preprocess.py"),
                    "-i", str(manifest), "-a", str(ann_partial), "-o", str(prep2),
                    "--annotation_format", "custom", "--index_all_cds",
                ],
                check=True, env={**os.environ, "PYTHONPATH": str(REPO)}, capture_output=True, text=True,
            )
            # Remove sibling preprocess_metadata.json to test direct --cds_indexing_mode annotated_only rejection
            (prep2 / "preprocess_metadata.json").unlink()
            bad_idx = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-index.py"),
                    "-f", str(prep2 / "cds.fasta.gz"),
                    "-m", str(prep2 / "feature_mapping.tsv.gz"),
                    "-g", str(prep2 / "genomes.tsv.gz"),
                    "-d", str(tmp / "idx_contradict"),
                    "--pathway_database", "packaged",
                    "--cds_indexing_mode", "annotated_only",
                    "--salmon_executable", str(fake_salmon),
                    "--sylph_executable", str(fake_sylph),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)}, capture_output=True, text=True,
            )
            self.assertNotEqual(bad_idx.returncode, 0)
            self.assertIn("Contradictory cds_indexing_mode", bad_idx.stderr + bad_idx.stdout)


class IndexAllCdsWorkflowTests(unittest.TestCase):
    def setUp(self):
        ok, reason = _can_run_nextflow()
        if not ok:
            self.skipTest(f"Nextflow unavailable: {reason}")
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        shutil.copy(REPO / "main.nf", self.root)
        shutil.copy(REPO / "nextflow.config", self.root)
        shutil.copytree(REPO / "conf", self.root / "conf")
        shutil.copytree(REPO / "modules", self.root / "modules")
        shutil.copytree(REPO / "tethys", self.root / "tethys", ignore=shutil.ignore_patterns("__pycache__"))
        shutil.copytree(REPO / "bin", self.root / "bin", ignore=shutil.ignore_patterns("__pycache__"))
        (self.root / "bin" / "python").symlink_to(sys.executable)
        self.local_cfg = self.root / "test_override.config"
        self.local_cfg.write_text(
            "process.cpus = 1\nprocess.memory = '1 GB'\nprocess.resourceLimits = [ cpus: 1, memory: 2.GB ]\n",
            encoding="utf-8",
        )
        scripts = self.root / "bin"
        (scripts / "pyrodigal").write_text(
            f"#!{sys.executable}\n"
            "import sys\nfrom pathlib import Path\n"
            "inp = Path(sys.argv[sys.argv.index('-i') + 1])\n"
            "faa = Path(sys.argv[sys.argv.index('-a') + 1])\n"
            "ffn = Path(sys.argv[sys.argv.index('-d') + 1])\n"
            "gid = inp.stem\n"
            "faa.write_text(f'>{gid}_1\\nMKT*\\n>{gid}_2\\nMGG*\\n')\n"
            "ffn.write_text(f'>{gid}_1\\nATGAAA\\n>{gid}_2\\nATGGGG\\n')\n"
            "print('##gff-version 3')\n",
            encoding="utf-8",
        )
        (scripts / "pyrodigal").chmod(0o755)
        (scripts / "skani").write_text(
            "#!/bin/sh\nwhile [ $# -gt 0 ]; do\n  if [ \"$1\" = \"-o\" ]; then out=\"$2\"; shift; fi\n  shift\ndone\n"
            "printf 'Ref_file\\tQuery_file\\tANI\\tAlign_fraction_ref\\tAlign_fraction_query\\n' > \"$out\"\n",
            encoding="utf-8",
        )
        (scripts / "skani").chmod(0o755)
        (scripts / "exec_annotation").write_text(
            f"#!{sys.executable}\n"
            "import sys\nfrom pathlib import Path\n"
            "if '--version' in sys.argv:\n    print('exec_annotation 1.3.0'); sys.exit(0)\n"
            "out = Path(sys.argv[sys.argv.index('-o') + 1])\n"
            "inp = Path(sys.argv[-1])\n"
            "first_id = next(l[1:].split()[0] for l in inp.read_text().splitlines() if l.startswith('>'))\n"
            "out.write_text(f'*\\t{first_id}\\tK00001\\t100.0\\t200.0\\t1e-30\\ttest\\n')\n",
            encoding="utf-8",
        )
        (scripts / "exec_annotation").chmod(0o755)
        (scripts / "tethys-preprocess.py").write_text(
            f"#!{sys.executable}\n"
            "import argparse, gzip, json\nfrom pathlib import Path\n"
            "p = argparse.ArgumentParser()\n"
            "p.add_argument('-i', required=True); p.add_argument('-a', required=True)\n"
            "p.add_argument('-o', required=True); p.add_argument('--annotation_format', default='custom')\n"
            "p.add_argument('--annotation_metadata', default=None)\n"
            "p.add_argument('--strict_annotations', action='store_true')\n"
            "p.add_argument('--index_all_cds', action='store_true')\n"
            "a = p.parse_args()\n"
            "out = Path(a.o); out.mkdir(parents=True, exist_ok=True)\n"
            "(out / 'flags.json').write_text(json.dumps({'index_all_cds': bool(a.index_all_cds)}))\n"
            "gzip.open(out / 'cds.fasta.gz', 'wt').write('>g1_1\\nATGAAA\\n')\n"
            "gzip.open(out / 'feature_mapping.tsv.gz', 'wt').write(\"g1_1\\t{'K00001'}\\tg1\\tC1\\n\")\n"
            "gzip.open(out / 'genomes.tsv.gz', 'wt').write('g1\\tg1.fna\\n')\n",
            encoding="utf-8",
        )
        (scripts / "tethys-index.py").write_text(
            f"#!{sys.executable}\n"
            "import argparse\nfrom pathlib import Path\n"
            "p = argparse.ArgumentParser(); p.add_argument('-d', required=True)\n"
            "a, _ = p.parse_known_args(); Path(a.d).mkdir(parents=True, exist_ok=True)\n",
            encoding="utf-8",
        )

    def test_nextflow_index_all_cds_default_true_and_false_override(self):
        genomes = self.root / "genomes"
        genomes.mkdir()
        (genomes / "g1.fna").write_text(">c1\nATGAAAATGGGG\n", encoding="utf-8")
        kofam = self.root / "kofam"
        kofam.mkdir()
        (kofam / ".stub").touch()
        pw = self.root / "modules_table.tsv"
        pw.write_text("module\tdefinition\tname\tclass\nM00001\tK00001\ttest\ttest\n", encoding="utf-8")
        env = {
            **os.environ,
            "PATH": f"{self.root / 'bin'}:{os.environ.get('PATH', '')}",
            "NXF_OFFLINE": "true",
            "NXF_DISABLE_CHECK_LATEST": "true",
        }

        out_def = self.root / "res_default"
        res1 = subprocess.run(
            [
                "nextflow", "run", "main.nf", "-c", str(self.local_cfg), "-ansi-log", "false",
                "--mode", "build", "--genomes_dir", str(genomes), "--kofam_db", str(kofam),
                "--pathway_db", str(pw), "--skip_checkm2", "true", "--outdir", str(out_def),
            ],
            cwd=self.root, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120,
        )
        self.assertEqual(res1.returncode, 0, res1.stdout)
        self.assertTrue(json.loads((out_def / "build/tethys/preprocess/flags.json").read_text())["index_all_cds"])

        out_off = self.root / "res_annotated_only"
        res2 = subprocess.run(
            [
                "nextflow", "run", "main.nf", "-c", str(self.local_cfg), "-ansi-log", "false",
                "--mode", "build", "--genomes_dir", str(genomes), "--kofam_db", str(kofam),
                "--pathway_db", str(pw), "--skip_checkm2", "true", "--index_all_cds", "false",
                "--outdir", str(out_off),
            ],
            cwd=self.root, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120,
        )
        self.assertEqual(res2.returncode, 0, res2.stdout)
        self.assertFalse(json.loads((out_off / "build/tethys/preprocess/flags.json").read_text())["index_all_cds"])


if __name__ == "__main__":
    unittest.main()
