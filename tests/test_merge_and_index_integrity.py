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

    def test_merge_strict_provenance_rejects_sha_shaped_legacy_index_id_and_missing_manifest(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx, idx_sha = self._make_index(tmp)
            out = tmp / "artifacts"

            # 1) Legacy index_id containing even a valid 64-hex SHA must fail under --require_provenance
            legacy_sha_id = {"index_id": idx_sha, "detection_policy": "legacy_gt_zero"}
            _write_sample_tables(tmp / "c1", "tax", "A", provenance=legacy_sha_id)
            _write_sample_tables(tmp / "c1", "func", "A", provenance=legacy_sha_id)
            res1 = self._run_merge(tmp / "c1" / "tax", tmp / "c1" / "func", out, idx, extra=["--require_provenance"])
            self.assertNotEqual(res1.returncode, 0, res1.stdout)
            self.assertIn("explicit 64-hex SHA-256 'index_sha256'", res1.stdout)
            self.assertFalse(out.exists() and list(out.glob("*.nc")))

            # 2) Missing index md5hashes.json MUST fail under --require_provenance when --index_directory is supplied
            idx_no_manifest = tmp / "idx_no_manifest"
            idx_no_manifest.mkdir()
            (idx_no_manifest / "config.json").write_text(
                json.dumps({"contains_genome_cluster_mapping": False, "contains_pathways": False}),
                encoding="utf-8",
            )
            valid_prov = {"index_sha256": "a" * 64, "detection_policy": "legacy_gt_zero"}
            _write_sample_tables(tmp / "c2", "tax", "A", provenance=valid_prov)
            _write_sample_tables(tmp / "c2", "func", "A", provenance=valid_prov)
            res2 = self._run_merge(
                tmp / "c2" / "tax", tmp / "c2" / "func", out, idx_no_manifest, extra=["--require_provenance"]
            )
            self.assertNotEqual(res2.returncode, 0, res2.stdout)
            self.assertIn("md5hashes.json", res2.stdout)
            self.assertFalse(out.exists() and list(out.glob("*.nc")))

            # 3) Explicit uppercase 64-hex index_sha256 matching lowercase manifest SHA succeeds
            upper_prov = {"index_sha256": idx_sha.upper(), "detection_policy": "legacy_gt_zero"}
            _write_sample_tables(tmp / "c3", "tax", "A", provenance=upper_prov)
            _write_sample_tables(tmp / "c3", "func", "A", provenance=upper_prov)
            res3 = self._run_merge(tmp / "c3" / "tax", tmp / "c3" / "func", out, idx, extra=["--require_provenance"])
            self.assertEqual(res3.returncode, 0, res3.stdout)

    def test_merge_preserves_case_sensitive_legacy_index_ids_and_normalizes_hex_sha(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx, idx_sha = self._make_index(tmp)

            # 1) RefA vs refa MUST be rejected (P1-N2 regression)
            _write_sample_tables(tmp / "c1", "tax", "A", provenance={"index_id": "RefA"})
            _write_sample_tables(tmp / "c1", "func", "A", provenance={"index_id": "refa"})
            res_diff = self._run_merge(tmp / "c1" / "tax", tmp / "c1" / "func", tmp / "out1", idx)
            self.assertNotEqual(res_diff.returncode, 0, res_diff.stdout)
            self.assertIn("Mixed index identities", res_diff.stdout)

            # 2) Exact-case RefA vs RefA is accepted in non-strict legacy mode
            _write_sample_tables(tmp / "c2", "tax", "A", provenance={"index_id": "RefA"})
            _write_sample_tables(tmp / "c2", "func", "A", provenance={"index_id": "RefA"})
            res_same = self._run_merge(tmp / "c2" / "tax", tmp / "c2" / "func", tmp / "out2", idx)
            self.assertEqual(res_same.returncode, 0, res_same.stdout)

            # 3) Validated 64-hex SHA-256 digests normalize case across branches
            _write_sample_tables(tmp / "c3", "tax", "A", provenance={"index_sha256": idx_sha.upper()})
            _write_sample_tables(tmp / "c3", "func", "A", provenance={"index_sha256": idx_sha.lower()})
            res_hex = self._run_merge(tmp / "c3" / "tax", tmp / "c3" / "func", tmp / "out3", idx)
            self.assertEqual(res_hex.returncode, 0, res_hex.stdout)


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


def _snapshot_tree(root: Path) -> dict[str, bytes]:
    return {
        p.relative_to(root).as_posix(): p.read_bytes()
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }


def _build_complete_synthetic_index(
    idx_dir: Path,
    *,
    genome_filepath: str = "/genomes/G1.fna",
    syldb_bytes: bytes = b"ORIGINAL_SYLPH_SKETCH_G1",
    include_pathways: bool = True,
) -> tuple[Path, str]:
    from tethys.index import SALMON_INDEX_REQUIRED_FILES, build_index_md5_manifest
    from tethys.pathway_ebi import EBI_ENGINE_NAME, get_ebi_engine_version, get_packaged_modules_table_path

    (idx_dir / "database").mkdir(parents=True, exist_ok=True)
    (idx_dir / "salmon_index").mkdir(parents=True, exist_ok=True)
    (idx_dir / "logs").mkdir(parents=True, exist_ok=True)
    (idx_dir / "tmp").mkdir(parents=True, exist_ok=True)

    for fn in SALMON_INDEX_REQUIRED_FILES:
        (idx_dir / "salmon_index" / fn).write_bytes(f"salmon:{fn}".encode("utf-8"))

    gene_to_data = {
        "g1": {"features": {"K00036"}, "id_genome": "G1", "id_genome_cluster": "C1"},
    }
    genome_to_data = {
        "G1": {"filepath": genome_filepath, "id_genome_cluster": "C1"},
    }
    with gzip.open(idx_dir / "database" / "gene_to_data.pkl.gz", "wb") as fh:
        pickle.dump(gene_to_data, fh)
    with gzip.open(idx_dir / "database" / "genome_to_data.pkl.gz", "wb") as fh:
        pickle.dump(genome_to_data, fh)
    (idx_dir / "database" / "genomes.syldb").write_bytes(syldb_bytes)

    config: dict = {
        "contains_genome_cluster_mapping": True,
        "contains_genome_filepaths": True,
        "contains_pathways": include_pathways,
    }
    if include_pathways:
        dst_tsv = idx_dir / "database" / "modules_table.tsv"
        shutil.copy(get_packaged_modules_table_path(), dst_tsv)
        config["pathway_engine"] = EBI_ENGINE_NAME
        config["pathway_engine_version"] = get_ebi_engine_version()
        config["pathway_db_source"] = "packaged"
        config["pathway_db_sha256"] = _sha256_bytes(dst_tsv.read_bytes())

    (idx_dir / "config.json").write_text(json.dumps(config, indent=2, sort_keys=True), encoding="utf-8")
    (idx_dir / "logs" / "sylph_genomes_sketcher.e").write_text("orig-log\n", encoding="utf-8")
    (idx_dir / "tmp" / "genome_filepaths.list").write_text(f"{genome_filepath}\n", encoding="utf-8")

    manifest = build_index_md5_manifest(idx_dir)
    md5_bytes = (json.dumps(manifest, indent=2, sort_keys=True) + "\n").encode("utf-8")
    (idx_dir / "md5hashes.json").write_bytes(md5_bytes)
    return idx_dir, _sha256_bytes(md5_bytes)


@unittest.skipUnless(all(find_spec(dep) for dep in MERGE_DEPS), "Full index/profile deps required")
class ScientificIndexVerificationAndRollbackTests(unittest.TestCase):
    def test_profile_taxonomy_rejects_substituted_sketch_and_missing_manifest(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            orig_idx, manifest_sha = _build_complete_synthetic_index(
                tmp / "orig" / "index",
                genome_filepath="/genomes/G1.fna",
                syldb_bytes=b"VALID_SKETCH_G1",
            )
            manifest = json.loads((orig_idx / "md5hashes.json").read_text(encoding="utf-8"))
            self.assertIn("database/genomes.syldb", manifest)
            self.assertIn("salmon_index/seq.bin", manifest)
            self.assertFalse(any(k.startswith(("logs/", "tmp/")) for k in manifest))

            # Relocate index to a completely different path
            relocated = tmp / "relocated" / "index"
            shutil.copytree(orig_idx, relocated)

            sketch = tmp / "reads.sylsp"
            sketch.write_bytes(b"reads-sketch")
            sylph_ran_sentinel = tmp / "sylph_invoked"
            # Fake sylph whose scientific output depends directly on genomes.syldb contents
            fake_sylph = tmp / "fake_sylph"
            fake_sylph.write_text(
                "#!/bin/sh\n"
                f"touch '{sylph_ran_sentinel}'\n"
                "syldb=''\n"
                "for arg in \"$@\"; do\n"
                "  case \"$arg\" in *.syldb) syldb=\"$arg\" ;; esac\n"
                "done\n"
                "printf 'Sample_file\\tGenome_file\\tTaxonomic_abundance\\tSequence_abundance\\n'\n"
                "if grep -q 'VALID_SKETCH_G1' \"$syldb\"; then\n"
                "  printf 'reads.sylsp\\t/genomes/G1.fna\\t100.0\\t100.0\\n'\n"
                "fi\n",
                encoding="utf-8",
            )
            fake_sylph.chmod(0o755)

            # 1) Control run on relocated index passes and writes run_provenance.json
            out_ctrl = tmp / "out_ctrl"
            res_ctrl = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-taxonomy.py"),
                    "-s", str(sketch), "-n", "S1", "-d", str(relocated), "-o", str(out_ctrl),
                    "--sylph_executable", str(fake_sylph),
                    "--index_manifest_sha256", manifest_sha,
                    "--write_provenance",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertEqual(res_ctrl.returncode, 0, res_ctrl.stdout)
            prov = json.loads((out_ctrl / "S1" / "output" / "run_provenance.json").read_text(encoding="utf-8"))
            self.assertEqual(prov["index_sha256"], manifest_sha)

            # 2) Substituted valid Sylph sketch (same filepath/manifest/SHA-256) MUST fail BEFORE running Sylph
            sylph_ran_sentinel.unlink()
            (relocated / "database" / "genomes.syldb").write_bytes(b"VALID_SKETCH_DIFFERENT_GENOME")
            out_sub = tmp / "out_sub"
            res_sub = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-taxonomy.py"),
                    "-s", str(sketch), "-n", "S1", "-d", str(relocated), "-o", str(out_sub),
                    "--sylph_executable", str(fake_sylph),
                    "--index_manifest_sha256", manifest_sha,
                    "--write_provenance",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_sub.returncode, 0, res_sub.stdout)
            self.assertIn("database/genomes.syldb", res_sub.stdout)
            self.assertIn("MD5 mismatch", res_sub.stdout)
            self.assertFalse(sylph_ran_sentinel.exists(), "Sylph must NOT run when genomes.syldb digest mismatches")
            self.assertFalse(out_sub.exists())

            # 3) Removing database/genomes.syldb from md5hashes.json and recomputing manifest SHA MUST fail
            (relocated / "database" / "genomes.syldb").write_bytes(b"VALID_SKETCH_G1")
            stripped_manifest = {k: v for k, v in manifest.items() if k != "database/genomes.syldb"}
            stripped_bytes = json.dumps(stripped_manifest, sort_keys=True).encode("utf-8")
            (relocated / "md5hashes.json").write_bytes(stripped_bytes)
            stripped_sha = _sha256_bytes(stripped_bytes)
            res_missing_entry = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-taxonomy.py"),
                    "-s", str(sketch), "-n", "S1", "-d", str(relocated), "-o", str(tmp / "out_me"),
                    "--sylph_executable", str(fake_sylph),
                    "--index_manifest_sha256", stripped_sha,
                    "--write_provenance",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_missing_entry.returncode, 0, res_missing_entry.stdout)
            self.assertIn("missing required digest entry for 'database/genomes.syldb'", res_missing_entry.stdout)
            self.assertFalse(sylph_ran_sentinel.exists())

            # 4) Deleting md5hashes.json fails by default, and fails with --write_provenance;
            #    only succeeds via explicit --allow_unverified_legacy_index (without --write_provenance).
            (relocated / "md5hashes.json").unlink()
            res_no_manifest = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-taxonomy.py"),
                    "-s", str(sketch), "-n", "S1", "-d", str(relocated), "-o", str(tmp / "out_nom"),
                    "--sylph_executable", str(fake_sylph),
                    "--write_provenance",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_no_manifest.returncode, 0, res_no_manifest.stdout)
            self.assertIn("Missing index manifest", res_no_manifest.stdout)
            self.assertFalse(sylph_ran_sentinel.exists())

            res_bad_combo = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-taxonomy.py"),
                    "-s", str(sketch), "-n", "S1", "-d", str(relocated), "-o", str(tmp / "out_combo"),
                    "--sylph_executable", str(fake_sylph),
                    "--allow_unverified_legacy_index", "--write_provenance",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_bad_combo.returncode, 0, res_bad_combo.stdout)

            out_legacy = tmp / "out_legacy"
            res_legacy = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-taxonomy.py"),
                    "-s", str(sketch), "-n", "S1", "-d", str(relocated), "-o", str(out_legacy),
                    "--sylph_executable", str(fake_sylph),
                    "--allow_unverified_legacy_index",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertEqual(res_legacy.returncode, 0, res_legacy.stdout)
            self.assertFalse((out_legacy / "S1" / "output" / "run_provenance.json").exists())

    def test_profile_pathway_rejects_altered_salmon_files_and_missing_manifest(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            orig_idx, manifest_sha = _build_complete_synthetic_index(tmp / "orig" / "index")
            manifest = json.loads((orig_idx / "md5hashes.json").read_text(encoding="utf-8"))
            relocated = tmp / "relocated" / "index"
            shutil.copytree(orig_idx, relocated)

            r1 = tmp / "s_R1.fastq"
            r2 = tmp / "s_R2.fastq"
            r1.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
            r2.write_text("@r2\nACGT\n+\nIIII\n", encoding="utf-8")
            salmon_ran_sentinel = tmp / "salmon_invoked"
            fake_salmon = tmp / "fake_salmon"
            fake_salmon.write_text(
                "#!/bin/sh\n"
                f"touch '{salmon_ran_sentinel}'\n"
                "outdir=''\n"
                "while [ $# -gt 0 ]; do\n"
                "  if [ \"$1\" = '--output' ]; then outdir=\"$2\"; shift 2; continue; fi\n"
                "  shift\n"
                "done\n"
                "mkdir -p \"$outdir/aux_info\"\n"
                "touch \"$outdir/aux_info/unmapped_names.txt\"\n"
                "printf 'Name\\tLength\\tEffectiveLength\\tTPM\\tNumReads\\ng1\\t1000\\t800\\t100.0\\t10.0\\n' > \"$outdir/quant.sf\"\n",
                encoding="utf-8",
            )
            fake_salmon.chmod(0o755)

            # 1) Control run on relocated index passes and writes run_provenance.json
            out_ctrl = tmp / "out_ctrl"
            res_ctrl = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "S1", "-d", str(relocated), "-o", str(out_ctrl),
                    "--salmon_executable", str(fake_salmon),
                    "--index_manifest_sha256", manifest_sha,
                    "--write_provenance",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertEqual(res_ctrl.returncode, 0, res_ctrl.stdout)
            prov = json.loads((out_ctrl / "S1" / "output" / "run_provenance.json").read_text(encoding="utf-8"))
            self.assertEqual(prov["index_sha256"], manifest_sha)

            # 2) Appending a single byte to salmon_index/seq.bin MUST fail BEFORE running Salmon
            salmon_ran_sentinel.unlink()
            seq_bin = relocated / "salmon_index" / "seq.bin"
            orig_seq_bin = seq_bin.read_bytes()
            seq_bin.write_bytes(orig_seq_bin + b"X")
            res_seq = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "S1", "-d", str(relocated), "-o", str(tmp / "out_seq"),
                    "--salmon_executable", str(fake_salmon),
                    "--index_manifest_sha256", manifest_sha,
                    "--write_provenance",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_seq.returncode, 0, res_seq.stdout)
            self.assertIn("salmon_index/seq.bin", res_seq.stdout)
            self.assertIn("MD5 mismatch", res_seq.stdout)
            self.assertFalse(salmon_ran_sentinel.exists(), "Salmon must NOT run when salmon_index/seq.bin mismatches")
            seq_bin.write_bytes(orig_seq_bin)

            # 3) Unexpected extra unmanifested file (ordinary OR dot-prefixed) inside salmon_index/ MUST fail
            for extra_name in ("extra.bin", ".extra.bin"):
                extra_bin = relocated / "salmon_index" / extra_name
                extra_bin.write_bytes(b"rogue")
                res_extra = subprocess.run(
                    [
                        sys.executable, str(REPO / "bin" / "tethys-profile-pathway.py"),
                        "-1", str(r1), "-2", str(r2), "-n", "S1", "-d", str(relocated), "-o", str(tmp / f"out_{extra_name}"),
                        "--salmon_executable", str(fake_salmon),
                        "--index_manifest_sha256", manifest_sha,
                    ],
                    env={**os.environ, "PYTHONPATH": str(REPO)},
                    text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
                )
                self.assertNotEqual(res_extra.returncode, 0, res_extra.stdout)
                self.assertIn(f"missing required digest entry for 'salmon_index/{extra_name}'", res_extra.stdout)
                self.assertFalse(salmon_ran_sentinel.exists())
                extra_bin.unlink()

            # 4) Removing salmon_index/seq.bin from md5hashes.json + recomputing manifest SHA MUST fail
            stripped = {k: v for k, v in manifest.items() if k != "salmon_index/seq.bin"}
            stripped_bytes = json.dumps(stripped, sort_keys=True).encode("utf-8")
            (relocated / "md5hashes.json").write_bytes(stripped_bytes)
            res_strip = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "S1", "-d", str(relocated), "-o", str(tmp / "out_strip"),
                    "--salmon_executable", str(fake_salmon),
                    "--index_manifest_sha256", _sha256_bytes(stripped_bytes),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_strip.returncode, 0, res_strip.stdout)
            self.assertIn("missing required digest entry for 'salmon_index/seq.bin'", res_strip.stdout)
            self.assertFalse(salmon_ran_sentinel.exists())

            # 5) Deleting md5hashes.json fails by default; only --allow_unverified_legacy_index permits it
            (relocated / "md5hashes.json").unlink()
            res_nom = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "S1", "-d", str(relocated), "-o", str(tmp / "out_nom"),
                    "--salmon_executable", str(fake_salmon),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_nom.returncode, 0, res_nom.stdout)
            self.assertIn("Missing index manifest", res_nom.stdout)
            self.assertFalse(salmon_ran_sentinel.exists())

            res_leg = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "S1", "-d", str(relocated), "-o", str(tmp / "out_leg"),
                    "--salmon_executable", str(fake_salmon),
                    "--allow_unverified_legacy_index",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertEqual(res_leg.returncode, 0, res_leg.stdout)

    def test_update_with_genomes_complete_rollback_at_every_boundary(self):
        import importlib.util
        from tethys.index import (
            build_index_md5_manifest,
            publish_staged_files_with_rollback,
            required_index_artifacts,
            verify_index_integrity,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            idx, orig_sha = _build_complete_synthetic_index(
                tmp / "idx",
                genome_filepath="/genomes/G1_old.fna",
                syldb_bytes=b"OLD_SKETCH_BYTES",
            )
            orig_snapshot = _snapshot_tree(idx)

            g_fna = tmp / "G1_new.fna"
            g_fna.write_text(">c1\nATGAAA\n", encoding="utf-8")
            genomes_tsv = tmp / "genomes.tsv"
            genomes_tsv.write_text(f"G1\t{g_fna}\n", encoding="utf-8")
            fake_salmon = tmp / "fake_salmon"
            fake_salmon.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            fake_salmon.chmod(0o755)

            # 1) Failing Sylph (exit 37) must preserve EVERY byte of the index, including logs/ and tmp/
            failing_sylph = tmp / "failing_sylph"
            failing_sylph.write_text("#!/bin/sh\necho 'sylph error' >&2\nexit 37\n", encoding="utf-8")
            failing_sylph.chmod(0o755)
            res_fail = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-index.py"),
                    "--update_with_genomes", "-g", str(genomes_tsv), "-d", str(idx),
                    "--salmon_executable", str(fake_salmon),
                    "--sylph_executable", str(failing_sylph),
                    "--index_manifest_sha256", orig_sha,
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_fail.returncode, 0, res_fail.stdout)
            self.assertEqual(_snapshot_tree(idx), orig_snapshot)
            self.assertEqual(list(idx.glob(".tethys_*")), [])

            # 2) Unit test publish_staged_files_with_rollback failing at EVERY replacement boundary
            relpaths = [
                "database/genomes.syldb",
                "database/genome_to_data.pkl.gz",
                "config.json",
                "md5hashes.json",
                "tmp/genome_filepaths.list",
                "logs/sylph_genomes_sketcher.e",
            ]
            for fail_target in relpaths:
                stage = tmp / f"stage_{fail_target.replace('/', '_')}"
                for rel in relpaths:
                    p = stage / rel
                    p.parent.mkdir(parents=True, exist_ok=True)
                    p.write_bytes(f"NEW_CONTENT_FOR_{rel}".encode("utf-8"))

                def faulty_replace(src, dst, _target=fail_target):
                    if dst.endswith(_target):
                        raise OSError(f"Injected failure replacing {_target}")
                    os.replace(src, dst)

                with self.subTest(fail_target=fail_target):
                    with self.assertRaisesRegex(OSError, "Injected failure"):
                        publish_staged_files_with_rollback(idx, stage, relpaths, replace_fn=faulty_replace)
                    self.assertEqual(_snapshot_tree(idx), orig_snapshot)
                    self.assertEqual(list(idx.glob(".tethys_*")), [])
                    verify_index_integrity(
                        idx,
                        required_index_artifacts(idx, mode="full", config=json.loads((idx / "config.json").read_text())),
                        expected_manifest_sha256=orig_sha,
                    )

            # 3) End-to-end CLI fault injection inside bin/tethys-index.py on config.json and md5hashes.json
            ok_sylph = tmp / "ok_sylph"
            ok_sylph.write_text(
                "#!/bin/sh\n"
                "echo 'sylph ran ok' >&2\n"
                "while [ $# -gt 0 ]; do\n"
                "  if [ \"$1\" = '-o' ]; then printf 'NEW_SKETCH_BYTES' > \"$2.syldb\"; shift 2; continue; fi\n"
                "  shift\n"
                "done\n",
                encoding="utf-8",
            )
            ok_sylph.chmod(0o755)

            spec = importlib.util.spec_from_file_location("tethys_index_cli", REPO / "bin" / "tethys-index.py")
            cli_mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(cli_mod)

            real_publish = cli_mod.publish_staged_files_with_rollback
            for fail_suffix in ("config.json", "md5hashes.json"):
                def wrapped_publish(target_root, stage_root, rels, _sfx=fail_suffix):
                    def _inj(src, dst):
                        if dst.endswith(_sfx):
                            raise OSError(f"Injected CLI failure on {_sfx}")
                        os.replace(src, dst)
                    return real_publish(target_root, stage_root, rels, replace_fn=_inj)

                with self.subTest(cli_fail_suffix=fail_suffix):
                    with mock.patch.object(cli_mod, "publish_staged_files_with_rollback", side_effect=wrapped_publish):
                        with mock.patch.object(
                            sys,
                            "argv",
                            [
                                "tethys-index.py", "--update_with_genomes",
                                "-g", str(genomes_tsv), "-d", str(idx),
                                "--salmon_executable", str(fake_salmon),
                                "--sylph_executable", str(ok_sylph),
                                "--index_manifest_sha256", orig_sha,
                            ],
                        ):
                            with self.assertRaisesRegex(OSError, "Injected CLI failure"):
                                cli_mod.main()
                    self.assertEqual(_snapshot_tree(idx), orig_snapshot)
                    self.assertEqual(list(idx.glob(".tethys_*")), [])

            # 4) Clean update succeeds and leaves a mutually consistent index + manifest
            res_ok = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-index.py"),
                    "--update_with_genomes", "-g", str(genomes_tsv), "-d", str(idx),
                    "--salmon_executable", str(fake_salmon),
                    "--sylph_executable", str(ok_sylph),
                    "--index_manifest_sha256", orig_sha,
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertEqual(res_ok.returncode, 0, res_ok.stdout)
            self.assertEqual((idx / "database" / "genomes.syldb").read_bytes(), b"NEW_SKETCH_BYTES")
            new_manifest = json.loads((idx / "md5hashes.json").read_text(encoding="utf-8"))
            self.assertEqual(new_manifest, build_index_md5_manifest(idx))
            self.assertFalse(any(k.startswith(("logs/", "tmp/")) for k in new_manifest))
            verify_index_integrity(
                idx,
                required_index_artifacts(idx, mode="full", config=json.loads((idx / "config.json").read_text())),
                expected_manifest_sha256=_sha256_bytes((idx / "md5hashes.json").read_bytes()),
            )

    @unittest.skipUnless(shutil.which("nextflow"), "Nextflow is required for workflow preflight and merge enforcement tests")
    def test_nextflow_preflight_and_merge_enforce_scientific_manifest_and_provenance(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir).resolve()
            shutil.copy(REPO / "main.nf", root)
            shutil.copytree(REPO / "modules", root / "modules")
            shutil.copytree(REPO / "tethys", root / "tethys", ignore=shutil.ignore_patterns("__pycache__"))
            (root / "nextflow.config").write_text("process.cpus = 1\n", encoding="utf-8")

            scripts = root / "bin"
            scripts.mkdir()
            (scripts / "python").write_text(f'#!/bin/sh\nexec "{sys.executable}" "$@"\n', encoding="utf-8")
            (scripts / "python").chmod(0o755)
            shutil.copy(REPO / "bin" / "tethys-merge.py", scripts)

            idx, manifest_sha = _build_complete_synthetic_index(
                root / "idx",
                include_pathways=False,
            )
            (root / "r1.fq").write_text("forward", encoding="utf-8")
            (root / "r2.fq").write_text("reverse", encoding="utf-8")
            sheet = root / "samplesheet.csv"
            sheet.write_text("sample_id,fastq_1,fastq_2\nsample A,r1.fq,r2.fq\n", encoding="utf-8")

            def run_nf(*args):
                return subprocess.run(
                    ["nextflow", "run", "main.nf", "-ansi-log", "false", *args],
                    cwd=root,
                    env={**os.environ, "NXF_OFFLINE": "true", "NXF_DISABLE_CHECK_LATEST": "true"},
                    text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120,
                )

            # 1) Altered genomes.syldb fails Nextflow preflight (0 tasks) with expected manifest SHA
            orig_syldb = (idx / "database" / "genomes.syldb").read_bytes()
            (idx / "database" / "genomes.syldb").write_bytes(b"SUBSTITUTED_SKETCH")
            res_sub = run_nf(
                "--mode", "profile", "--index_dir", str(idx),
                "--index_manifest_sha256", manifest_sha,
                "--samplesheet", str(sheet), "-with-trace", "trace_sub.tsv",
            )
            self.assertNotEqual(res_sub.returncode, 0, res_sub.stdout)
            self.assertIn("database/genomes.syldb", res_sub.stdout)
            self.assertIn("MD5 mismatch", res_sub.stdout)
            self.assertFalse((root / "trace_sub.tsv").exists() and len((root / "trace_sub.tsv").read_text().splitlines()) > 1)
            (idx / "database" / "genomes.syldb").write_bytes(orig_syldb)

            # 2) Altered salmon_index/seq.bin fails Nextflow preflight (0 tasks) even without --index_manifest_sha256
            orig_seq = (idx / "salmon_index" / "seq.bin").read_bytes()
            (idx / "salmon_index" / "seq.bin").write_bytes(orig_seq + b"Z")
            res_seq = run_nf(
                "--mode", "profile", "--index_dir", str(idx),
                "--samplesheet", str(sheet), "-with-trace", "trace_seq.tsv",
            )
            self.assertNotEqual(res_seq.returncode, 0, res_seq.stdout)
            self.assertIn("salmon_index/seq.bin", res_seq.stdout)
            self.assertIn("MD5 mismatch", res_seq.stdout)
            self.assertFalse((root / "trace_seq.tsv").exists() and len((root / "trace_seq.tsv").read_text().splitlines()) > 1)
            (idx / "salmon_index" / "seq.bin").write_bytes(orig_seq)

            # 2b) Dot-prefixed unmanifested file inside salmon_index/ also fails Nextflow preflight (0 tasks)
            hidden_extra = idx / "salmon_index" / ".extra.bin"
            hidden_extra.write_bytes(b"hidden-rogue")
            res_hidden = run_nf(
                "--mode", "profile", "--index_dir", str(idx),
                "--index_manifest_sha256", manifest_sha,
                "--samplesheet", str(sheet), "-with-trace", "trace_hidden.tsv",
            )
            self.assertNotEqual(res_hidden.returncode, 0, res_hidden.stdout)
            self.assertIn("missing required digest entry for 'salmon_index/.extra.bin'", res_hidden.stdout)
            self.assertFalse((root / "trace_hidden.tsv").exists() and len((root / "trace_hidden.tsv").read_text().splitlines()) > 1)
            hidden_extra.unlink()

            # 3) Deleting md5hashes.json on a real-structure index fails Nextflow preflight (0 tasks)
            orig_md5 = (idx / "md5hashes.json").read_bytes()
            (idx / "md5hashes.json").unlink()
            res_nom = run_nf(
                "--mode", "profile", "--index_dir", str(idx),
                "--samplesheet", str(sheet), "-with-trace", "trace_nom.tsv",
            )
            self.assertNotEqual(res_nom.returncode, 0, res_nom.stdout)
            self.assertIn("Missing index md5hashes.json", res_nom.stdout)
            self.assertFalse((root / "trace_nom.tsv").exists() and len((root / "trace_nom.tsv").read_text().splitlines()) > 1)
            (idx / "md5hashes.json").write_bytes(orig_md5)

            # 4) MERGE_ARTIFACTS enforces --require_provenance and --expected_samples on local --mode profile:
            #    stub profilers that emit valid parquets WITHOUT run_provenance.json MUST fail in MERGE_ARTIFACTS!
            tax_stub_noprov = (
                "import argparse\nfrom pathlib import Path\nimport pandas as pd\n"
                "p = argparse.ArgumentParser(); p.add_argument('-n'); p.add_argument('-o', type=Path)\n"
                "a, _ = p.parse_known_args()\n"
                "out = a.o / a.n / 'output'; out.mkdir(parents=True)\n"
                "df = pd.DataFrame({'abundance': [100.0]}, index=pd.Index(['G1'], name='id_genome'))\n"
                "df.to_parquet(out / 'taxonomic_abundance.genomes.parquet')\n"
                "df.to_parquet(out / 'sequence_abundance.genomes.parquet')\n"
                "dfc = pd.DataFrame({'abundance': [100.0]}, index=pd.Index(['C1'], name='id_genome_cluster'))\n"
                "dfc.to_parquet(out / 'taxonomic_abundance.genome_clusters.parquet')\n"
                "dfc.to_parquet(out / 'sequence_abundance.genome_clusters.parquet')\n"
            )
            func_stub_noprov = (
                "import argparse\nfrom pathlib import Path\nimport pandas as pd\n"
                "p = argparse.ArgumentParser(); p.add_argument('-n'); p.add_argument('-o', type=Path)\n"
                "a, _ = p.parse_known_args()\n"
                "out = a.o / a.n / 'output'; out.mkdir(parents=True)\n"
                "mi_g = pd.MultiIndex.from_tuples([('G1', 'K00036')], names=['id_genome', 'id_feature'])\n"
                "pd.DataFrame({'number_of_reads': [5.0]}, index=mi_g).to_parquet(out / 'feature_abundances.genomes.number_of_reads.parquet')\n"
                "pd.DataFrame({'tpm': [10.0]}, index=mi_g).to_parquet(out / 'feature_abundances.genomes.tpm.parquet')\n"
                "prev_g = pd.DataFrame({'K00036': [1]}, index=pd.Index(['G1'], name='id_genome'))\n"
                "prev_g.to_parquet(out / 'feature_prevalence.genomes.parquet')\n"
                "prev_g.to_parquet(out / 'feature_prevalence-binary.genomes.parquet')\n"
                "mi_c = pd.MultiIndex.from_tuples([('C1', 'K00036')], names=['id_genome_cluster', 'id_feature'])\n"
                "pd.DataFrame({'number_of_reads': [5.0]}, index=mi_c).to_parquet(out / 'feature_abundances.genome_clusters.number_of_reads.parquet')\n"
                "pd.DataFrame({'tpm': [10.0]}, index=mi_c).to_parquet(out / 'feature_abundances.genome_clusters.tpm.parquet')\n"
                "prev_c = pd.DataFrame({'K00036': [1]}, index=pd.Index(['C1'], name='id_genome_cluster'))\n"
                "prev_c.to_parquet(out / 'feature_prevalence.genome_clusters.parquet')\n"
                "prev_c.to_parquet(out / 'feature_prevalence-binary.genome_clusters.parquet')\n"
                "pd.DataFrame({'K00036': [1.0]}, index=pd.Index(['C1'], name='id_genome_cluster')).to_parquet(out / 'feature_prevalence-ratio.genome_clusters.parquet')\n"
            )
            (scripts / "tethys-profile-taxonomy.py").write_text(tax_stub_noprov, encoding="utf-8")
            (scripts / "tethys-profile-pathway.py").write_text(func_stub_noprov, encoding="utf-8")
            res_noprov = run_nf(
                "--mode", "profile", "--index_dir", str(idx),
                "--samplesheet", str(sheet), "--outdir", str(root / "out_noprov"),
            )
            self.assertNotEqual(res_noprov.returncode, 0, res_noprov.stdout)
            self.assertIn("Missing required run_provenance.json", res_noprov.stdout)

            # 5) With matching run_provenance.json emitted, MERGE_ARTIFACTS passes with --require_provenance + --expected_samples
            prov_trailer = (
                "import json\n"
                f"(out / 'run_provenance.json').write_text(json.dumps({{'index_sha256': {manifest_sha!r}, 'detection_policy': 'legacy_gt_zero'}}))\n"
            )
            (scripts / "tethys-profile-taxonomy.py").write_text(tax_stub_noprov + prov_trailer, encoding="utf-8")
            (scripts / "tethys-profile-pathway.py").write_text(func_stub_noprov + prov_trailer, encoding="utf-8")
            out_ok = root / "out_ok"
            res_ok = run_nf(
                "--mode", "profile", "--index_dir", str(idx),
                "--index_manifest_sha256", manifest_sha,
                "--samplesheet", str(sheet), "--outdir", str(out_ok),
            )
            self.assertEqual(res_ok.returncode, 0, res_ok.stdout)
            self.assertTrue((out_ok / "artifacts" / "taxonomic_abundance.genomes.nc").is_file())
            self.assertTrue((out_ok / "artifacts" / "feature.genomes.nc").is_file())


if __name__ == "__main__":
    unittest.main()
