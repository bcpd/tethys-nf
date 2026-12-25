import ast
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

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

MERGE_DEPS = ("pandas", "pyarrow", "xarray", "h5netcdf", "tqdm", "pyexeggutor", "kegg_pathways_completeness")


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _md5_file(path: Path) -> str:
    h = hashlib.md5()
    h.update(path.read_bytes())
    return h.hexdigest()


def _write_sample_tables(
    root: Path,
    branch: str,
    sample_dir: str,
    *,
    genome: str = "G1",
    ko: str = "K00001",
    value: float = 5.0,
    corrupt_tpm: bool = False,
    provenance: dict | None = None,
) -> Path:
    import pandas as pd

    sample_root = root / branch / sample_dir
    out = sample_root / "output"
    out.mkdir(parents=True, exist_ok=True)
    if provenance is not None:
        (sample_root / "run_provenance.json").write_text(json.dumps(provenance), encoding="utf-8")

    if branch == "tax":
        df = pd.DataFrame({"abundance": [value]}, index=[genome])
        df.to_parquet(out / "taxonomic_abundance.genomes.parquet")
        (df * 2).to_parquet(out / "sequence_abundance.genomes.parquet")
    elif branch == "func":
        idx = pd.MultiIndex.from_tuples([(genome, ko)], names=["id_genome", "id_feature"])
        pd.DataFrame({"number_of_reads": [value]}, index=idx).to_parquet(
            out / "feature_abundances.genomes.number_of_reads.parquet"
        )
        tpm_path = out / "feature_abundances.genomes.tpm.parquet"
        if corrupt_tpm:
            tpm_path.write_bytes(b"NOT_A_VALID_PARQUET_FILE")
        else:
            pd.DataFrame({"tpm": [value * 3]}, index=idx).to_parquet(tpm_path)
        prev = pd.DataFrame({ko: [1]}, index=[genome])
        prev.to_parquet(out / "feature_prevalence.genomes.parquet")
        prev.to_parquet(out / "feature_prevalence-binary.genomes.parquet")
    else:
        raise ValueError(branch)
    return sample_root


@unittest.skipUnless(all(find_spec(dep) for dep in MERGE_DEPS), "Merge dependencies are required")
class MergeIntegrityTests(unittest.TestCase):
    def _run_merge(self, tax_dir: Path, func_dir: Path, out_dir: Path, index_dir: Path, extra: list[str] | None = None):
        cmd = [
            sys.executable,
            str(REPO / "bin" / "tethys-merge.py"),
            "-t",
            str(tax_dir),
            "-p",
            str(func_dir),
            "-d",
            str(index_dir),
            "-o",
            str(out_dir),
            *(extra or []),
        ]
        return subprocess.run(
            cmd,
            env={**os.environ, "PYTHONPATH": str(REPO)},
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=60,
        )

    def _make_index(self, root: Path, md5_payload: dict | None = None) -> tuple[Path, str]:
        idx = root / "index"
        idx.mkdir(parents=True, exist_ok=True)
        (idx / "config.json").write_text(
            json.dumps({"contains_genome_cluster_mapping": False, "contains_pathways": False}),
            encoding="utf-8",
        )
        md5_bytes = json.dumps(md5_payload or {"config.json": "abc"}, sort_keys=True).encode("utf-8")
        (idx / "md5hashes.json").write_bytes(md5_bytes)
        return idx, _sha256_bytes(md5_bytes)

    def test_merge_rejects_mismatched_tax_and_func_samples(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx, _ = self._make_index(tmp)
            _write_sample_tables(tmp, "tax", "sample=A")
            _write_sample_tables(tmp, "func", "B")
            out = tmp / "artifacts"
            res = self._run_merge(tmp / "tax", tmp / "func", out, idx)
            self.assertNotEqual(res.returncode, 0, res.stdout)
            self.assertIn("Sample set mismatch", res.stdout)
            self.assertFalse(out.exists() and list(out.glob("*.nc")), f"Unexpected outputs: {list(out.glob('*')) if out.exists() else []}")

    def test_merge_rejects_duplicate_normalized_sample_ids_within_branch(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx, _ = self._make_index(tmp)
            _write_sample_tables(tmp, "tax", "A")
            _write_sample_tables(tmp, "tax", "sample=A")
            _write_sample_tables(tmp, "func", "A")
            out = tmp / "artifacts"
            res = self._run_merge(tmp / "tax", tmp / "func", out, idx)
            self.assertNotEqual(res.returncode, 0, res.stdout)
            self.assertIn("Duplicate normalized sample ID", res.stdout)
            self.assertFalse(out.exists() and list(out.glob("*.nc")))

    def test_merge_rejects_mixed_index_identities_in_provenance(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx, idx_sha = self._make_index(tmp)
            prov_a = {"index_sha256": idx_sha, "detection_policy": "legacy_gt0"}
            prov_b = {"index_sha256": "0" * 64, "detection_policy": "legacy_gt0"}
            _write_sample_tables(tmp, "tax", "A", provenance=prov_a)
            _write_sample_tables(tmp, "func", "A", provenance=prov_a)
            _write_sample_tables(tmp, "tax", "B", provenance=prov_b)
            _write_sample_tables(tmp, "func", "B", provenance=prov_b)
            out = tmp / "artifacts"
            res = self._run_merge(tmp / "tax", tmp / "func", out, idx)
            self.assertNotEqual(res.returncode, 0, res.stdout)
            self.assertIn("index", res.stdout.lower())
            self.assertFalse(out.exists() and list(out.glob("*.nc")))

    def test_merge_rejects_mixed_verified_and_unverified_samples(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx, idx_sha = self._make_index(tmp)
            prov = {"index_sha256": idx_sha, "detection_policy": "legacy_gt0"}
            _write_sample_tables(tmp, "tax", "A", provenance=prov)
            _write_sample_tables(tmp, "func", "A", provenance=prov)
            _write_sample_tables(tmp, "tax", "B", provenance=None)
            _write_sample_tables(tmp, "func", "B", provenance=None)
            out = tmp / "artifacts"
            res = self._run_merge(tmp / "tax", tmp / "func", out, idx)
            self.assertNotEqual(res.returncode, 0, res.stdout)
            self.assertIn("provenance", res.stdout.lower())
            self.assertFalse(out.exists() and list(out.glob("*.nc")))

    def test_merge_require_provenance_rejects_unverified_legacy_samples(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx, _ = self._make_index(tmp)
            _write_sample_tables(tmp, "tax", "A")
            _write_sample_tables(tmp, "func", "A")
            out = tmp / "artifacts"
            res = self._run_merge(tmp / "tax", tmp / "func", out, idx, extra=["--require_provenance"])
            self.assertNotEqual(res.returncode, 0, res.stdout)
            self.assertNotIn("unrecognized arguments", res.stdout)
            self.assertIn("Missing required run_provenance.json", res.stdout)
            self.assertFalse(out.exists() and list(out.glob("*.nc")))

    def test_merge_atomic_failure_preserves_existing_artifacts(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx, _ = self._make_index(tmp)
            _write_sample_tables(tmp, "tax", "A")
            _write_sample_tables(tmp, "func", "A", corrupt_tpm=True)
            out = tmp / "artifacts"
            out.mkdir()
            tax_nc = out / "taxonomic_abundance.genomes.nc"
            feat_nc = out / "feature.genomes.nc"
            tax_nc.write_bytes(b"PREVIOUS_VALID_TAX_ARTIFACT")
            feat_nc.write_bytes(b"PREVIOUS_VALID_FEAT_ARTIFACT")

            res = self._run_merge(tmp / "tax", tmp / "func", out, idx)
            self.assertNotEqual(res.returncode, 0, res.stdout)
            self.assertEqual(tax_nc.read_bytes(), b"PREVIOUS_VALID_TAX_ARTIFACT")
            self.assertEqual(feat_nc.read_bytes(), b"PREVIOUS_VALID_FEAT_ARTIFACT")
            self.assertEqual(list(out.glob(".tethys_merge_staging_*")), [])

    def test_merge_succeeds_for_matching_cohort_with_disjoint_features_and_provenance(self):
        import xarray as xr

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx, idx_sha = self._make_index(tmp)
            prov = {"index_sha256": idx_sha, "detection_policy": "legacy_gt0"}
            _write_sample_tables(tmp, "tax", "sample=A", ko="K00001", value=2.0, provenance=prov)
            _write_sample_tables(tmp, "func", "A", ko="K00001", value=2.0, provenance=prov)
            _write_sample_tables(tmp, "tax", "B", ko="K00002", value=4.0, provenance=prov)
            _write_sample_tables(tmp, "func", "sample=B", ko="K00002", value=4.0, provenance=prov)
            out = tmp / "artifacts"
            res = self._run_merge(tmp / "tax", tmp / "func", out, idx, extra=["--require_provenance"])
            self.assertEqual(res.returncode, 0, res.stdout)
            self.assertEqual(
                {p.name for p in out.iterdir()},
                {"taxonomic_abundance.genomes.nc", "feature.genomes.nc"},
            )
            with xr.open_dataset(out / "taxonomic_abundance.genomes.nc", engine="h5netcdf") as ds:
                self.assertEqual(ds.samples.values.tolist(), ["A", "B"])

    def test_merge_strict_provenance_rejects_short_index_id_and_missing_policy(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx, idx_sha = self._make_index(tmp)
            out = tmp / "artifacts"

            # 1) Short arbitrary index_id must fail under --require_provenance
            bad_prov_id = {"index_id": "short-id", "detection_policy": "legacy_gt_zero"}
            _write_sample_tables(tmp, "tax", "A", ko="K00001", value=2.0, provenance=bad_prov_id)
            _write_sample_tables(tmp, "func", "A", ko="K00001", value=2.0, provenance=bad_prov_id)
            res1 = self._run_merge(tmp / "tax", tmp / "func", out, idx, extra=["--require_provenance"])
            self.assertNotEqual(res1.returncode, 0, res1.stdout)
            self.assertIn("64-hex SHA-256", res1.stdout)

            # 2) Valid 64-hex index_sha256 without detection_policy must fail under --require_provenance
            bad_prov_pol = {"index_sha256": idx_sha}
            _write_sample_tables(tmp / "c2", "tax", "A", ko="K00001", value=2.0, provenance=bad_prov_pol)
            _write_sample_tables(tmp / "c2", "func", "A", ko="K00001", value=2.0, provenance=bad_prov_pol)
            res2 = self._run_merge(tmp / "c2" / "tax", tmp / "c2" / "func", out, idx, extra=["--require_provenance"])
            self.assertNotEqual(res2.returncode, 0, res2.stdout)
            self.assertIn("detection_policy", res2.stdout)


class ExecutableInputAndPathwayPreflightTests(unittest.TestCase):
    def test_no_eval_calls_in_tethys_or_bin(self):
        offenders = []
        for folder in (REPO / "tethys", REPO / "bin"):
            for pyfile in sorted(folder.glob("*.py")):
                tree = ast.parse(pyfile.read_text(encoding="utf-8"), filename=str(pyfile))
                for node in ast.walk(tree):
                    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "eval":
                        offenders.append(f"{pyfile.relative_to(REPO)}:{node.lineno}")
        self.assertEqual(offenders, [], f"Unsafe eval() calls found: {offenders}")

    def test_parse_feature_collection_rejects_code_execution_and_invalid_types(self):
        # Load tethys.index even when optional pyfastx is absent in the test venv
        if "pyfastx" not in sys.modules and find_spec("pyfastx") is None:
            sys.modules["pyfastx"] = mock.MagicMock()
        from tethys.index import parse_feature_collection

        self.assertEqual(parse_feature_collection("{'K00001', 'K00002'}"), {"K00001", "K00002"})
        self.assertEqual(parse_feature_collection("['K00001']"), {"K00001"})
        self.assertEqual(parse_feature_collection("('K00003',)"), {"K00003"})

        with tempfile.TemporaryDirectory() as tmpdir:
            sentinel = Path(tmpdir) / "pwned"
            payload = f"__import__('pathlib').Path({str(sentinel)!r}).write_text('x')"
            with self.assertRaises(ValueError):
                parse_feature_collection(payload)
            self.assertFalse(sentinel.exists(), "Payload executed during feature parsing!")

        for bad in ("{'a': 1}", "123", "{123}", "set()", "[]", "{' '}", ""):
            with self.assertRaises(ValueError, msg=f"Should reject {bad!r}"):
                parse_feature_collection(bad)

    def test_verify_file_sha256_and_index_integrity_abort_before_pickle_load(self):
        if "pyfastx" not in sys.modules and find_spec("pyfastx") is None:
            sys.modules["pyfastx"] = mock.MagicMock()
        from tethys.index import verify_file_sha256, verify_index_integrity

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            pkl = tmp / "database" / "pathway_to_data.pkl.gz"
            pkl.parent.mkdir(parents=True)
            with gzip.open(pkl, "wb") as fh:
                pickle.dump({"M00001": {"ko_to_nodes": {"K00001": [1]}}}, fh)

            good_sha = _sha256_bytes(pkl.read_bytes())
            self.assertEqual(verify_file_sha256(pkl, good_sha, label="pathway_db"), good_sha)

            with mock.patch("pickle.load") as mocked_load:
                with self.assertRaises(ValueError):
                    verify_file_sha256(pkl, "0" * 64, label="pathway_db")
                mocked_load.assert_not_called()

            # Build index manifest, then tamper with pickle bytes
            manifest_path = tmp / "md5hashes.json"
            manifest = {"database/pathway_to_data.pkl.gz": _md5_file(pkl)}
            manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
            manifest_sha = _sha256_bytes(manifest_path.read_bytes())

            # Untampered passes both with and without explicit manifest SHA
            verify_index_integrity(tmp, ["database/pathway_to_data.pkl.gz"], expected_manifest_sha256=manifest_sha)

            # Wrong manifest SHA aborts
            with mock.patch("pickle.load") as mocked_load:
                with self.assertRaises(ValueError):
                    verify_index_integrity(tmp, ["database/pathway_to_data.pkl.gz"], expected_manifest_sha256="f" * 64)
                mocked_load.assert_not_called()

            # Tampered pickle aborts even without explicit manifest SHA
            pkl.write_bytes(pkl.read_bytes() + b"tampered")
            with mock.patch("pickle.load") as mocked_load:
                with self.assertRaises(ValueError):
                    verify_index_integrity(tmp, ["database/pathway_to_data.pkl.gz"])
                mocked_load.assert_not_called()

    def test_canonical_manifest_survives_relocation_and_catches_missing_or_tampered_entries(self):
        from tethys.index import build_index_md5_manifest, verify_index_integrity

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            orig = tmp / "build" / "tethys" / "index"
            (orig / "database").mkdir(parents=True)
            (orig / "config.json").write_text('{"contains_pathways": false}', encoding="utf-8")
            (orig / "database" / "gene_to_data.pkl.gz").write_bytes(b"gene-bytes")
            (orig / "database" / "genome_to_data.pkl.gz").write_bytes(b"genome-bytes")

            manifest = build_index_md5_manifest(orig)
            self.assertNotIn("md5hashes.json", manifest)
            self.assertIn("config.json", manifest)
            self.assertIn("database/gene_to_data.pkl.gz", manifest)
            self.assertTrue(all(not k.startswith("/") and not k.startswith("build/") for k in manifest))
            (orig / "md5hashes.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
            manifest_sha = _sha256_bytes((orig / "md5hashes.json").read_bytes())

            # Relocate index directory to a completely different path
            relocated = tmp / "moved_elsewhere" / "idx_copy"
            shutil.copytree(orig, relocated)
            verify_index_integrity(
                relocated,
                ["config.json", "database/gene_to_data.pkl.gz", "database/genome_to_data.pkl.gz"],
                expected_manifest_sha256=manifest_sha,
            )

            # Missing required digest entry fails even without expected_manifest_sha256
            partial = {k: v for k, v in manifest.items() if k != "database/gene_to_data.pkl.gz"}
            (relocated / "md5hashes.json").write_text(json.dumps(partial), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "missing required digest entry"):
                verify_index_integrity(relocated, ["database/gene_to_data.pkl.gz"])

            # Legacy prefixed manifest normalizes cleanly AND still catches tampering
            legacy_prefixed = {f"build/tethys/index/{k}": v for k, v in manifest.items()}
            (relocated / "md5hashes.json").write_text(json.dumps(legacy_prefixed), encoding="utf-8")
            verify_index_integrity(relocated, ["config.json", "database/gene_to_data.pkl.gz"])
            (relocated / "database" / "gene_to_data.pkl.gz").write_bytes(b"CORRUPTED")
            with self.assertRaisesRegex(ValueError, "MD5 mismatch"):
                verify_index_integrity(relocated, ["database/gene_to_data.pkl.gz"])

    @unittest.skipUnless(all(find_spec(dep) for dep in ("pyexeggutor", "kegg_pathways_completeness")), "Index CLI deps required")
    def test_update_with_genomes_verifies_existing_index_and_rolls_back_on_sylph_failure(self):
        from tethys.index import build_index_md5_manifest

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
            orig_cfg = json.dumps({"contains_genome_filepaths": False})
            (idx / "config.json").write_text(orig_cfg, encoding="utf-8")
            (idx / "md5hashes.json").write_text(json.dumps(build_index_md5_manifest(idx)), encoding="utf-8")

            g_fna = tmp / "G1.fna"
            g_fna.write_text(">c1\nATGAAA\n", encoding="utf-8")
            genomes_tsv = tmp / "genomes.tsv"
            genomes_tsv.write_text(f"G1\t{g_fna}\n", encoding="utf-8")
            fake_salmon = tmp / "fake_salmon"
            fake_salmon.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            fake_salmon.chmod(0o755)
            failing_sylph = tmp / "failing_sylph"
            failing_sylph.write_text("#!/bin/sh\necho 'sylph boom' >&2\nexit 13\n", encoding="utf-8")
            failing_sylph.chmod(0o755)

            # 1) Failing sylph must NOT overwrite existing config.json
            res_fail = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-index.py"),
                    "--update_with_genomes", "-g", str(genomes_tsv), "-d", str(idx),
                    "--salmon_executable", str(fake_salmon),
                    "--sylph_executable", str(failing_sylph),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_fail.returncode, 0, res_fail.stdout)
            self.assertEqual((idx / "config.json").read_text(encoding="utf-8"), orig_cfg)

            # 2) Tampered genome_to_data.pkl.gz fails upfront integrity check before loading
            (idx / "database" / "genome_to_data.pkl.gz").write_bytes(b"TAMPERED")
            res_tamper = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-index.py"),
                    "--update_with_genomes", "-g", str(genomes_tsv), "-d", str(idx),
                    "--salmon_executable", str(fake_salmon),
                    "--sylph_executable", str(failing_sylph),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_tamper.returncode, 0, res_tamper.stdout)
            self.assertIn("MD5 mismatch", res_tamper.stdout)

    @unittest.skipUnless(all(find_spec(dep) for dep in ("pyexeggutor", "kegg_pathways_completeness")), "Index CLI deps required")
    def test_standalone_tethys_index_rejects_missing_or_bad_sha_pathway_db(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "cds.fasta"
            fasta.write_text(">g1\nATGAAA\n", encoding="utf-8")
            fm = tmp / "feature_mapping.tsv"
            fm.write_text("g1\t{'K00001'}\tG1\n", encoding="utf-8")
            genomes = tmp / "genomes.tsv"
            genomes.write_text("G1\t/tmp/G1.fna\n", encoding="utf-8")
            fake_bin = tmp / "fake_tool"
            fake_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            fake_bin.chmod(0o755)

            # 1) Nonexistent explicit --pathway_database fails immediately before building dirs
            out1 = tmp / "idx1"
            res1 = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-index.py"),
                    "-f", str(fasta),
                    "-m", str(fm),
                    "-g", str(genomes),
                    "-d", str(out1),
                    "--salmon_executable", str(fake_bin),
                    "--sylph_executable", str(fake_bin),
                    "--pathway_database", str(tmp / "missing.pkl.gz"),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=30,
            )
            self.assertNotEqual(res1.returncode, 0, res1.stdout)
            self.assertIn("Pathway database not found", res1.stdout)
            self.assertFalse(out1.exists())

            # 2) Omitting --pathway_database does not silently invoke KEGG REST download
            out2 = tmp / "idx2"
            res2 = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-index.py"),
                    "-f", str(fasta),
                    "-m", str(fm),
                    "-g", str(genomes),
                    "-d", str(out2),
                    "--salmon_executable", str(fake_bin),
                    "--sylph_executable", str(fake_bin),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=30,
            )
            self.assertNotEqual(res2.returncode, 0, res2.stdout)
            self.assertIn("--pathway_database", res2.stdout)
            self.assertFalse(out2.exists())

            # 3) Explicit --pathway_database with mismatched --pathway_database_sha256 fails before creating index
            pw = tmp / "database.pkl.gz"
            pw.write_bytes(b"NOT_EVEN_PICKLE")
            out3 = tmp / "idx3"
            res3 = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-index.py"),
                    "-f", str(fasta),
                    "-m", str(fm),
                    "-g", str(genomes),
                    "-d", str(out3),
                    "--salmon_executable", str(fake_bin),
                    "--sylph_executable", str(fake_bin),
                    "--pathway_database", str(pw),
                    "--pathway_database_sha256", "0" * 64,
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=30,
            )
            self.assertNotEqual(res3.returncode, 0, res3.stdout)
            self.assertIn("SHA-256 mismatch", res3.stdout)
            self.assertFalse(out3.exists())

    @unittest.skipUnless(shutil.which("nextflow"), "Nextflow is required for preflight tests")
    def test_workflow_preflight_requires_explicit_pathway_db_and_verifies_digests(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir).resolve()
            shutil.copy(REPO / "main.nf", root)
            shutil.copytree(REPO / "modules", root / "modules")
            (root / "nextflow.config").write_text("process.cpus = 1\n", encoding="utf-8")

            genomes = root / "genomes"
            genomes.mkdir()
            (genomes / "g1.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")
            kofam = root / "kofam"
            kofam.mkdir()
            (kofam / ".stub").touch()
            pw = root / "pathway.pkl.gz"
            pw.write_bytes(b"dummy-pathway-bytes")

            def run_nf(*args):
                return subprocess.run(
                    ["nextflow", "run", "main.nf", "-ansi-log", "false", *args],
                    cwd=root,
                    env={**os.environ, "NXF_OFFLINE": "true", "NXF_DISABLE_CHECK_LATEST": "true"},
                    text=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    timeout=120,
                )

            # 1) Missing --pathway_db fails at preflight (0 tasks)
            res_missing = run_nf(
                "--mode", "build",
                "--genomes_dir", str(genomes),
                "--kofam_db", str(kofam),
                "--skip_checkm2", "true",
                "-with-trace", "trace_missing.tsv",
            )
            self.assertNotEqual(res_missing.returncode, 0, res_missing.stdout)
            self.assertIn("Missing --pathway_db", res_missing.stdout)
            self.assertFalse((root / "trace_missing.tsv").exists() and len((root / "trace_missing.tsv").read_text().splitlines()) > 1)

            # 2) Wrong --pathway_db_sha256 fails at preflight (0 tasks)
            res_bad_pw = run_nf(
                "--mode", "build",
                "--genomes_dir", str(genomes),
                "--kofam_db", str(kofam),
                "--pathway_db", str(pw),
                "--pathway_db_sha256", "0" * 64,
                "--skip_checkm2", "true",
                "-with-trace", "trace_bad_pw.tsv",
            )
            self.assertNotEqual(res_bad_pw.returncode, 0, res_bad_pw.stdout)
            self.assertIn("SHA-256 mismatch", res_bad_pw.stdout)
            self.assertFalse((root / "trace_bad_pw.tsv").exists() and len((root / "trace_bad_pw.tsv").read_text().splitlines()) > 1)

            # 3) Wrong --index_manifest_sha256 fails at preflight in --mode profile (0 tasks)
            idx = root / "idx"
            idx.mkdir()
            (idx / "config.json").write_text("{}", encoding="utf-8")
            (idx / "md5hashes.json").write_text('{"config.json": "abc"}', encoding="utf-8")
            (root / "r1.fq").write_text("forward", encoding="utf-8")
            (root / "r2.fq").write_text("reverse", encoding="utf-8")
            sheet = root / "samplesheet.csv"
            sheet.write_text("sample_id,fastq_1,fastq_2\ns1,r1.fq,r2.fq\n", encoding="utf-8")

            res_bad_idx = run_nf(
                "--mode", "profile",
                "--index_dir", str(idx),
                "--index_manifest_sha256", "f" * 64,
                "--samplesheet", str(sheet),
                "-with-trace", "trace_bad_idx.tsv",
            )
            self.assertNotEqual(res_bad_idx.returncode, 0, res_bad_idx.stdout)
            self.assertIn("SHA-256 mismatch", res_bad_idx.stdout)
            self.assertFalse((root / "trace_bad_idx.tsv").exists() and len((root / "trace_bad_idx.tsv").read_text().splitlines()) > 1)


if __name__ == "__main__":
    unittest.main()
