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
from importlib.util import find_spec
from pathlib import Path
from unittest import mock

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

EBI_DEPS = ("networkx", "kegg_pathways_completeness", "pandas", "pyarrow", "pyexeggutor")


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def _md5_file(path: Path) -> str:
    h = hashlib.md5()
    h.update(path.read_bytes())
    return h.hexdigest()


@unittest.skipUnless(all(find_spec(dep) for dep in EBI_DEPS), "EBI pathway dependencies required")
class TestEbiPathwayAdapter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from tethys.pathway_ebi import (
            build_compiled_module_graphs,
            get_packaged_modules_table_path,
        )

        cls.modules_tsv = get_packaged_modules_table_path()
        cls.db = build_compiled_module_graphs(cls.modules_tsv)

    def test_zero_pickle_load_during_compile_and_scoring(self):
        from tethys.pathway_ebi import (
            build_compiled_module_graphs,
            calculate_ebi_pathway_coverage,
            load_ko_to_modules,
            resolve_modules_table_path,
        )

        with mock.patch("pickle.load", side_effect=AssertionError("pickle.load must never be called")):
            resolved, source = resolve_modules_table_path("packaged")
            self.assertEqual(source, "packaged")
            self.assertTrue(resolved.is_file())

            mod_to_kos, ko_to_mods = load_ko_to_modules(resolved)
            self.assertGreaterEqual(len(mod_to_kos), 500)
            self.assertIn("M00008", mod_to_kos)
            self.assertIn("K00036", ko_to_mods)

            db = build_compiled_module_graphs(resolved)
            cov = calculate_ebi_pathway_coverage(
                {"g1": {"K00036", "K01057", "K01690", "K01625"}},
                db,
            )
            self.assertEqual(cov[("g1", "M00008")], 1.0)

    def test_resolve_directory_and_reject_binary_pickle(self):
        from tethys.pathway_ebi import resolve_modules_table_path, validate_modules_table

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            subdir = tmp / "ebi_dir"
            subdir.mkdir()
            tsv = subdir / "modules_table.tsv"
            tsv.write_text("module\tdefinition\tname\tclass\nM00005\tK00948\tPRPP\tCarbohydrate\n", encoding="utf-8")

            resolved, src = resolve_modules_table_path(subdir)
            self.assertEqual(resolved, tsv)
            self.assertEqual(src, "local")

            gz_pkl = tmp / "database.pkl.gz"
            with gzip.open(gz_pkl, "wb") as fh:
                pickle.dump({"M00005": {}}, fh)
            with self.assertRaisesRegex(ValueError, "Unsupported binary/gzip/pickle"):
                validate_modules_table(gz_pkl)

            raw_pkl = tmp / "database.pkl"
            raw_pkl.write_bytes(pickle.dumps({"M00005": {}}))
            with self.assertRaisesRegex(ValueError, "Unsupported binary/gzip/pickle"):
                validate_modules_table(raw_pkl)

    def test_synthetic_ko_semantics_linear_or_and_optional_placeholder(self):
        from tethys.pathway_ebi import calculate_ebi_pathway_coverage

        # M00008: K00036 (K01057,K07404) K01690 K01625
        # M00597: K08928+K08929 (2-subunit AND complex)
        # M00019: K01652+(K01653,K11258) K00053 K01687 K00826 (4 steps; step 1 is 2-subunit complex)
        # M00076: -- K01136 K01217 K01135 K01197 K01195 (contains '--' missing-step placeholder)
        # M00009: TCA cycle (contains optional '-K00177-K00176' and '-(K00242,...)')
        genomes = {
            "g_linear_full": {"K00036", "K01057", "K01690", "K01625"},
            "g_linear_half": {"K00036", "K01057"},
            "g_or_alt": {"K00036", "K07404", "K01690", "K01625"},
            "g_and2_full": {"K08928", "K08929"},
            "g_and2_miss1": {"K08928"},
            "g_m19_full": {"K01652", "K01653", "K00053", "K01687", "K00826"},
            "g_m19_miss_sub": {"K01652", "K00053", "K01687", "K00826"},
            "g_m76_placeholder": {"K01136", "K01217", "K01135", "K01197", "K01195"},
            "g_m9_no_opt": {
                "K01647", "K01681", "K00031", "K00174", "K00175",
                "K01902", "K01903", "K00239", "K00240", "K00241", "K01676", "K00026",
            },
            "g_unmatched": {"K99999"},
            "g_empty": set(),
        }
        cov = calculate_ebi_pathway_coverage(genomes, self.db)

        self.assertEqual(cov[("g_linear_full", "M00008")], 1.0)
        self.assertEqual(cov[("g_linear_half", "M00008")], 0.5)
        self.assertEqual(cov[("g_or_alt", "M00008")], 1.0)
        self.assertEqual(cov[("g_and2_full", "M00597")], 1.0)
        # EBI proportional subunit credit for '+' complexes:
        self.assertEqual(cov[("g_and2_miss1", "M00597")], 0.5)
        self.assertEqual(cov[("g_m19_full", "M00019")], 1.0)
        self.assertEqual(cov[("g_m19_miss_sub", "M00019")], 0.875)
        # '--' placeholder and '-K' optional subunits carry weight 0:
        self.assertEqual(cov[("g_m76_placeholder", "M00076")], 1.0)
        self.assertEqual(cov[("g_m9_no_opt", "M00009")], 1.0)
        # Unmatched / empty produce no spurious entries:
        self.assertFalse(any(g == "g_unmatched" for g, _ in cov))
        self.assertFalse(any(g == "g_empty" for g, _ in cov))

    def test_matches_upstream_ebi_calculate_percentage(self):
        import copy
        from kegg_pathways_completeness.bin.give_completeness import CompletenessCalculator
        from kegg_pathways_completeness.bin.make_graphs import GraphsGenerator
        import networkx as nx
        from tethys.pathway_ebi import score_module_completeness

        gen = GraphsGenerator(input_file=str(self.modules_tsv), output_dir=tempfile.gettempdir())
        raw_defs = dict(gen._read_modules_from_tsv())
        calc = CompletenessCalculator.__new__(CompletenessCalculator)

        cases = [
            ("M00008", {"K00036", "K01057", "K01690", "K01625"}),
            ("M00008", {"K00036", "K07404"}),
            ("M00597", {"K08928"}),
            ("M00019", {"K01652", "K00053", "K01687", "K00826"}),
            ("M00076", {"K01136", "K01217", "K01135"}),
        ]
        for mod, kos in cases:
            G = nx.MultiDiGraph()
            G.add_node(0, color="green")
            G.add_node(1, color="red")
            G, dict_edges, unnecessary = gen.recursive_parsing(
                G=G, dict_edges={}, unnecessary_nodes=[],
                expression=raw_defs[mod], start_node=0, end_node=1, weight=1,
            )
            ebi_pct, _, _, _ = calc.calculate_percentage(copy.deepcopy(G), dict_edges, unnecessary, list(kos))
            expected = (ebi_pct or 0.0) / 100.0
            actual = score_module_completeness(self.db.compiled[mod], kos)
            self.assertAlmostEqual(actual, expected, places=6, msg=f"Mismatch on {mod} with {kos}")

    def test_custom_variable_total_weight_dag_fallback(self):
        from tethys.pathway_ebi import build_compiled_module_graphs, calculate_ebi_pathway_coverage

        with tempfile.TemporaryDirectory() as tmpdir:
            tsv = Path(tmpdir) / "custom_modules.tsv"
            # Branch 1 has '-- K00001' (total weight 0.5), Branch 2 has 'K00002 K00003' (total weight 1.0)
            tsv.write_text(
                "module\tdefinition\tname\tclass\n"
                "M99901\t((-- K00001),(K00002 K00003))\tVariableWeightTest\tTest\n",
                encoding="utf-8",
            )
            db = build_compiled_module_graphs(tsv)
            self.assertIsNone(db.compiled["M99901"].const_total_weight)
            cov = calculate_ebi_pathway_coverage(
                {
                    "g_branch1": {"K00001"},
                    "g_branch2_half": {"K00002"},
                    "g_branch2_full": {"K00002", "K00003"},
                },
                db,
            )
            self.assertEqual(cov[("g_branch1", "M99901")], 1.0)
            self.assertEqual(cov[("g_branch2_half", "M99901")], 0.5)
            self.assertEqual(cov[("g_branch2_full", "M99901")], 1.0)

    def test_empty_pathway_aggregation_returns_typed_empty_dataframe(self):
        from tethys.profile_pathway import (
            aggregate_pathway_abundance_and_append_coverage,
            build_feature_pathway_dictionary,
        )

        f2p = build_feature_pathway_dictionary(self.db)
        df_feat = pd.DataFrame(
            {"number_of_reads": [10.0], "tpm": [100.0]},
            index=pd.MultiIndex.from_tuples([("G1", "K99999")], names=["id_genome", "id_feature"]),
        )
        df_path = aggregate_pathway_abundance_and_append_coverage(df_feat, f2p, {})
        self.assertTrue(df_path.empty)
        self.assertEqual(list(df_path.index.names), ["id_genome", "id_pathway"])
        self.assertEqual(list(df_path.columns), ["number_of_reads", "tpm", "coverage"])

    def test_super_modules_and_m01062_upstream_behavior(self):
        from tethys.pathway_ebi import score_module_completeness

        all_kos = {tok for tok in self.db.ko_to_modules if tok.startswith("K")}
        wholly_nested = ["M00611", "M00612", "M00613", "M00614", "M00617", "M00618"]
        for mod in wholly_nested:
            self.assertEqual(
                score_module_completeness(self.db.compiled[mod], all_kos),
                0.0,
                f"Expected wholly nested super-module {mod} to score 0.0 on KO-only input",
            )

        for mod in ("M00615", "M00616"):
            self.assertEqual(
                score_module_completeness(self.db.compiled[mod], all_kos),
                0.5,
                f"Expected mixed KO/module super-module {mod} to reach 0.5 on KO-only input",
            )

        # Upstream EBI 1.4.4 M01062 contains a trailing space inside a parenthesized group,
        # introducing an empty weighted edge (weight 0.25) that caps KO-only coverage at 0.75.
        self.assertEqual(
            score_module_completeness(self.db.compiled["M01062"], all_kos),
            0.75,
        )

    def test_validate_modules_table_rejects_duplicate_headers_and_modules(self):
        from tethys.pathway_ebi import build_compiled_module_graphs, validate_modules_table

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            dup_hdr = tmp / "dup_hdr.tsv"
            dup_hdr.write_text(
                "module\tdefinition\tmodule\nM00005\tK00948\tM00005\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "duplicate header columns"):
                validate_modules_table(dup_hdr)

            dup_mod = tmp / "dup_mod.tsv"
            dup_mod.write_text(
                "module\tdefinition\tname\tclass\n"
                "M00005\tK00948\tFirst\tTest\n"
                "M00005\tK00036\tSecond\tTest\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "Duplicate module ID"):
                build_compiled_module_graphs(dup_mod)

            dup_case = tmp / "dup_case.tsv"
            dup_case.write_text(
                "module\tdefinition\tname\tclass\n"
                "M00005\tK00948\tFirst\tTest\n"
                "m00005\tK00036\tSecond\tTest\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "Duplicate module ID"):
                validate_modules_table(dup_case)

            padded_mod = tmp / "padded_mod.tsv"
            padded_mod.write_text(
                "module\tdefinition\tname\tclass\n"
                " M00005 \tK00948\tPadded\tTest\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "leading/trailing whitespace"):
                validate_modules_table(padded_mod)


@unittest.skipUnless(all(find_spec(dep) for dep in EBI_DEPS), "EBI pathway dependencies required")
class TestEbiProfileEndToEnd(unittest.TestCase):
    def _build_mock_index(self, idx_dir: Path, *, legacy_only: bool = False) -> Path:
        from tethys.pathway_ebi import EBI_ENGINE_NAME, get_ebi_engine_version, get_packaged_modules_table_path

        (idx_dir / "database").mkdir(parents=True, exist_ok=True)
        salmon_dir = idx_dir / "salmon_index"
        salmon_dir.mkdir(parents=True, exist_ok=True)
        for fn in [
            "seq.bin", "info.json", "pre_indexing.log", "ref_indexing.log",
            "ctable.bin", "refAccumLengths.bin", "mphf.bin", "versionInfo.json",
            "duplicate_clusters.tsv", "ctg_offsets.bin", "reflengths.bin",
            "pos.bin", "refseq.bin", "complete_ref_lens.bin", "rank.bin",
        ]:
            (salmon_dir / fn).write_bytes(b"x")

        # Two genomes in one cluster C1:
        # G1 expresses K00036, K01057 (2/4 of M00008 -> 0.5)
        # G2 expresses K01690, K01625 (2/4 of M00008 -> 0.5)
        # Cluster C1 union has all 4 KOs -> M00008 coverage == 1.0!
        gene_to_data = {
            "g1_1": {"features": {"K00036"}, "id_genome": "G1", "id_genome_cluster": "C1"},
            "g1_2": {"features": {"K01057"}, "id_genome": "G1", "id_genome_cluster": "C1"},
            "g2_1": {"features": {"K01690"}, "id_genome": "G2", "id_genome_cluster": "C1"},
            "g2_2": {"features": {"K01625"}, "id_genome": "G2", "id_genome_cluster": "C1"},
        }
        genome_to_data = {
            "G1": {"id_genome_cluster": "C1"},
            "G2": {"id_genome_cluster": "C1"},
        }
        with gzip.open(idx_dir / "database" / "gene_to_data.pkl.gz", "wb") as fh:
            pickle.dump(gene_to_data, fh)
        with gzip.open(idx_dir / "database" / "genome_to_data.pkl.gz", "wb") as fh:
            pickle.dump(genome_to_data, fh)

        config = {
            "contains_pathways": True,
            "contains_genome_cluster_mapping": True,
        }
        manifest = {
            "database/gene_to_data.pkl.gz": _md5_file(idx_dir / "database" / "gene_to_data.pkl.gz"),
            "database/genome_to_data.pkl.gz": _md5_file(idx_dir / "database" / "genome_to_data.pkl.gz"),
        }
        if legacy_only:
            legacy_pkl = idx_dir / "database" / "pathway_to_data.pkl.gz"
            with gzip.open(legacy_pkl, "wb") as fh:
                pickle.dump({"M00008": {"ko_to_nodes": {}}}, fh)
            manifest["database/pathway_to_data.pkl.gz"] = _md5_file(legacy_pkl)
        else:
            src_tsv = get_packaged_modules_table_path()
            dst_tsv = idx_dir / "database" / "modules_table.tsv"
            shutil.copy(src_tsv, dst_tsv)
            config["pathway_engine"] = EBI_ENGINE_NAME
            config["pathway_engine_version"] = get_ebi_engine_version()
            config["pathway_db_source"] = "packaged"
            config["pathway_db_sha256"] = _sha256_file(dst_tsv)
            manifest["database/modules_table.tsv"] = _md5_file(dst_tsv)

        (idx_dir / "config.json").write_text(json.dumps(config, indent=2), encoding="utf-8")
        manifest["config.json"] = _md5_file(idx_dir / "config.json")
        (idx_dir / "md5hashes.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        return idx_dir

    def test_profile_pathway_cli_genomes_and_cluster_union_plus_guards(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            r1 = tmp / "sampleA_R1.fastq"
            r2 = tmp / "sampleA_R2.fastq"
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
                "g1_1\t1000\t800\t250000.0\t10.0\n"
                "g1_2\t1000\t800\t250000.0\t10.0\n"
                "g2_1\t1000\t800\t250000.0\t10.0\n"
                "g2_2\t1000\t800\t250000.0\t10.0\n"
                "EOF\n",
                encoding="utf-8",
            )
            fake_salmon.chmod(0o755)
            fake_samtools = tmp / "fake_samtools"
            fake_samtools.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            fake_samtools.chmod(0o755)

            # 1) Valid EBI index succeeds end-to-end
            idx_ok = self._build_mock_index(tmp / "idx_ok")
            out_dir = tmp / "prof_out"
            res = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "sampleA",
                    "-d", str(idx_ok), "-o", str(out_dir),
                    "--salmon_executable", str(fake_salmon),
                    "--samtools_executable", str(fake_samtools),
                    "--index_manifest_sha256", _sha256_file(idx_ok / "md5hashes.json"),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=60,
            )
            self.assertEqual(res.returncode, 0, res.stdout)

            g_cov = pd.read_parquet(out_dir / "sampleA" / "output" / "pathway_abundances.genomes.coverage.parquet")
            gc_cov = pd.read_parquet(out_dir / "sampleA" / "output" / "pathway_abundances.genome_clusters.coverage.parquet")
            self.assertAlmostEqual(float(g_cov.loc[("G1", "M00008"), "coverage"]), 0.5, places=6)
            self.assertAlmostEqual(float(g_cov.loc[("G2", "M00008"), "coverage"]), 0.5, places=6)
            self.assertAlmostEqual(float(gc_cov.loc[("C1", "M00008"), "coverage"]), 1.0, places=6)

            # 2) Legacy v1.0.0 pickle-only index fails loudly with actionable message
            idx_legacy = self._build_mock_index(tmp / "idx_legacy", legacy_only=True)
            res_legacy = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "sampleA",
                    "-d", str(idx_legacy), "-o", str(tmp / "prof_legacy"),
                    "--salmon_executable", str(fake_salmon),
                    "--samtools_executable", str(fake_samtools),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=30,
            )
            self.assertNotEqual(res_legacy.returncode, 0, res_legacy.stdout)
            self.assertIn("legacy pathway pickle", res_legacy.stdout)

            # 3) Tampered modules_table.tsv (>16 bytes) fails integrity check before running Salmon
            (idx_ok / "database" / "modules_table.tsv").write_text(
                "module\tdefinition\tname\tclass\nM00005\tK00948\ttampered\tTest\n",
                encoding="utf-8",
            )
            res_tampered = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "sampleA",
                    "-d", str(idx_ok), "-o", str(tmp / "prof_tampered"),
                    "--salmon_executable", str(fake_salmon),
                    "--samtools_executable", str(fake_samtools),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=30,
            )
            self.assertNotEqual(res_tampered.returncode, 0, res_tampered.stdout)
            self.assertIn("MD5 mismatch", res_tampered.stdout)

    def test_tethys_index_rejects_binary_pickle_before_creating_index(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "cds.fasta"
            fasta.write_text(">g1\nATGAAA\n", encoding="utf-8")
            fm = tmp / "feature_mapping.tsv"
            fm.write_text("g1\t{'K00036'}\tG1\n", encoding="utf-8")
            genomes = tmp / "genomes.tsv"
            genomes.write_text("G1\t/tmp/G1.fna\n", encoding="utf-8")
            fake_bin = tmp / "fake_tool"
            fake_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            fake_bin.chmod(0o755)

            gz_pkl = tmp / "legacy.pkl.gz"
            with gzip.open(gz_pkl, "wb") as fh:
                pickle.dump({}, fh)

            out_idx = tmp / "idx_bad"
            res = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-index.py"),
                    "-f", str(fasta), "-m", str(fm), "-g", str(genomes), "-d", str(out_idx),
                    "--salmon_executable", str(fake_bin),
                    "--sylph_executable", str(fake_bin),
                    "--pathway_database", str(gz_pkl),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=30,
            )
            self.assertNotEqual(res.returncode, 0, res.stdout)
            self.assertIn("Unsupported binary/gzip/pickle", res.stdout)
            self.assertFalse(out_idx.exists())

    @unittest.skipUnless(shutil.which("nextflow"), "Nextflow is required for workflow packaged pathway test")
    def test_nextflow_build_accepts_packaged_pathway_db_token(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir).resolve()
            shutil.copy(REPO / "main.nf", root)
            shutil.copytree(REPO / "modules", root / "modules")
            (root / "nextflow.config").write_text("process.cpus = 1\n", encoding="utf-8")
            scripts = root / "bin"
            scripts.mkdir()
            (scripts / "python").write_text(f'#!/bin/sh\nexec "{sys.executable}" "$@"\n', encoding="utf-8")
            (scripts / "python").chmod(0o755)
            (scripts / "pyrodigal").write_text(
                f"#!{sys.executable}\nimport shutil, sys\n"
                "for flag in ('-a', '-d'):\n"
                "    shutil.copyfile(sys.argv[sys.argv.index('-i')+1], sys.argv[sys.argv.index(flag)+1])\n",
                encoding="utf-8",
            )
            (scripts / "pyrodigal").chmod(0o755)
            (scripts / "append_geneid_to_prodigal_gff.py").write_text("", encoding="utf-8")
            (scripts / "skani").write_text("#!/bin/sh\ntouch skani_output.tsv\n", encoding="utf-8")
            (scripts / "skani").chmod(0o755)
            (scripts / "edgelist_to_clusters.py").write_text(
                "from pathlib import Path\n"
                "for name in ('genome_clusters.tsv', 'representatives.tsv'):\n"
                "    (Path('build/clusters') / name).touch()\n",
                encoding="utf-8",
            )
            (scripts / "hmmstat").write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            (scripts / "hmmstat").chmod(0o755)
            (scripts / "exec_annotation").write_text(
                "#!/bin/sh\n"
                "while [ $# -gt 0 ]; do\n"
                "  if [ \"$1\" = '-o' ]; then out=\"$2\"; shift 2; continue; fi\n"
                "  shift\n"
                "done\n"
                "printf 'g1_1\\tK00036\\n' > \"$out\"\n",
                encoding="utf-8",
            )
            (scripts / "exec_annotation").chmod(0o755)
            shutil.copy(REPO / "bin" / "tethys-build-manifest.py", scripts)
            (scripts / "tethys-preprocess.py").write_text(
                "import gzip\nfrom pathlib import Path\n"
                "out = Path('build/tethys/preprocess')\n"
                "out.mkdir(parents=True, exist_ok=True)\n"
                "gzip.open(out / 'cds.fasta.gz', 'wt').write('>g1_1\\nATGAAA\\n')\n"
                "gzip.open(out / 'feature_mapping.tsv.gz', 'wt').write(\"g1_1\\t{'K00036'}\\tg1\\tC1\\n\")\n"
                "gzip.open(out / 'genomes.tsv.gz', 'wt').write('g1\\tg1.fna\\n')\n",
                encoding="utf-8",
            )
            (scripts / "tethys-index.py").write_text(
                "import argparse, json, pathlib\n"
                "p = argparse.ArgumentParser()\n"
                "p.add_argument('-d'); p.add_argument('--pathway_database'); p.add_argument('--pathway_database_sha256', default=None)\n"
                "a, _ = p.parse_known_args()\n"
                "out = pathlib.Path(a.d); out.mkdir(parents=True, exist_ok=True)\n"
                "(out / 'config.json').write_text(json.dumps({'pathway_database_arg': a.pathway_database, 'sha_arg': a.pathway_database_sha256}))\n",
                encoding="utf-8",
            )

            genomes = root / "genomes"
            genomes.mkdir()
            (genomes / "g1.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")
            kofam = root / "kofam"
            kofam.mkdir(parents=True)
            (kofam / ".stub").touch()

            env = {
                **os.environ,
                "NXF_OFFLINE": "true",
                "NXF_DISABLE_CHECK_LATEST": "true",
            }
            res = subprocess.run(
                [
                    "nextflow", "run", "main.nf", "-ansi-log", "false",
                    "--mode", "build",
                    "--genomes_dir", str(genomes),
                    "--kofam_db", str(kofam),
                    "--pathway_db", "packaged",
                    "--pathway_db_sha256", "a" * 64,
                    "--skip_checkm2", "true",
                    "--outdir", "results",
                ],
                cwd=root,
                env=env,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=120,
            )
            self.assertEqual(res.returncode, 0, res.stdout)
            cfg = json.loads((root / "results" / "build" / "tethys" / "index" / "config.json").read_text())
            self.assertEqual(cfg["pathway_database_arg"], "packaged")
            self.assertEqual(cfg["sha_arg"], "a" * 64)


if __name__ == "__main__":
    unittest.main()
