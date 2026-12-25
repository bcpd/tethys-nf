import gzip
import os
import pickle
import shutil
import subprocess
import sys
import tempfile
import unittest
from importlib.util import find_spec
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

ARRAY_DEPS = ("numpy", "xarray", "h5netcdf")


def _write_synthetic_arm(
    root: Path,
    *,
    cluster_labels: tuple[str, str] = ("PSLC-00001", "PSLC-00002"),
    cluster_membership: dict[str, str] | None = None,
    cluster_prevalence: list[list[list[int]]] | None = None,
    cluster_ratio: list[list[list[float]]] | None = None,
    cluster_coverage: list[list[list[float]]] | None = None,
    excluded_genomes: list[str] | None = None,
) -> Path:
    import numpy as np
    import xarray as xr

    c1, c2 = cluster_labels
    if cluster_membership is None:
        cluster_membership = {"G1": c1, "G2": c1, "G3": c2}
    if cluster_prevalence is None:
        cluster_prevalence = [[[2, 1], [1, 0]]]
    if cluster_ratio is None:
        cluster_ratio = [[[1.0, 0.5], [1.0, 0.0]]]
    if cluster_coverage is None:
        cluster_coverage = [[[1.0], [0.5]]]

    db_dir = root / "build" / "tethys" / "index" / "database"
    prep_dir = root / "build" / "tethys" / "preprocess"
    art_dir = root / "artifacts"
    db_dir.mkdir(parents=True, exist_ok=True)
    prep_dir.mkdir(parents=True, exist_ok=True)
    art_dir.mkdir(parents=True, exist_ok=True)

    gene_to_data = {
        "g1_1": {"features": {"K00036"}, "id_genome": "G1", "id_genome_cluster": cluster_membership["G1"]},
        "g2_1": {"features": {"K00036", "K01057"}, "id_genome": "G2", "id_genome_cluster": cluster_membership["G2"]},
        "g3_1": {"features": {"K00036"}, "id_genome": "G3", "id_genome_cluster": cluster_membership["G3"]},
    }
    genome_to_data = {
        gid: {"id_genome_cluster": cid} for gid, cid in cluster_membership.items()
    }
    with gzip.open(db_dir / "gene_to_data.pkl.gz", "wb") as fh:
        pickle.dump(gene_to_data, fh)
    with gzip.open(db_dir / "genome_to_data.pkl.gz", "wb") as fh:
        pickle.dump(genome_to_data, fh)

    with gzip.open(prep_dir / "cds.fasta.gz", "wt", encoding="utf-8") as fh:
        fh.write(">g1_1\nATGAAA\n>g2_1\nATGCCC\n>g3_1\nATGGGG\n")

    if excluded_genomes is not None:
        (prep_dir / "genomes_excluded.list").write_text(
            "\n".join(excluded_genomes) + ("\n" if excluded_genomes else ""),
            encoding="utf-8",
        )

    samples = ["S1"]
    genomes = ["G1", "G2", "G3"]
    features = ["K00036", "K01057"]
    pathways = ["M00008"]

    ds_fg = xr.Dataset(
        {
            "prevalence": (("samples", "genomes", "features"), np.array([[[1, 0], [1, 1], [1, 0]]], dtype=np.int32)),
            "prevalence-binary": (("samples", "genomes", "features"), np.array([[[1, 0], [1, 1], [1, 0]]], dtype=np.int32)),
        },
        coords={"samples": samples, "genomes": genomes, "features": features},
    )
    ds_fg.to_netcdf(art_dir / "feature.genomes.nc", engine="h5netcdf")

    ds_fc = xr.Dataset(
        {
            "prevalence": (("samples", "genome_clusters", "features"), np.array(cluster_prevalence, dtype=np.int32)),
            "prevalence-binary": (
                ("samples", "genome_clusters", "features"),
                (np.array(cluster_prevalence, dtype=np.int32) > 0).astype(np.int32),
            ),
            "prevalence-ratio": (("samples", "genome_clusters", "features"), np.array(cluster_ratio, dtype=np.float64)),
        },
        coords={"samples": samples, "genome_clusters": [c1, c2], "features": features},
    )
    ds_fc.to_netcdf(art_dir / "feature.genome_clusters.nc", engine="h5netcdf")

    ds_pg = xr.Dataset(
        {
            "coverage": (("samples", "genomes", "pathways"), np.array([[[0.25], [0.5], [0.25]]], dtype=np.float64)),
        },
        coords={"samples": samples, "genomes": genomes, "pathways": pathways},
    )
    ds_pg.to_netcdf(art_dir / "pathway.genomes.nc", engine="h5netcdf")

    ds_pc = xr.Dataset(
        {
            "coverage": (("samples", "genome_clusters", "pathways"), np.array(cluster_coverage, dtype=np.float64)),
        },
        coords={"samples": samples, "genome_clusters": [c1, c2], "pathways": pathways},
    )
    ds_pc.to_netcdf(art_dir / "pathway.genome_clusters.nc", engine="h5netcdf")
    return root


@unittest.skipUnless(all(find_spec(dep) for dep in ARRAY_DEPS), "numpy, xarray, and h5netcdf required")
class TestBenchmarkComparator(unittest.TestCase):
    def test_relabeled_clusters_with_matching_members_and_values_pass(self):
        from benchmarks.exact_dedup.run_benchmark import verify_lossless_equivalence

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            arm_a = _write_synthetic_arm(
                tmp / "arm_a",
                cluster_labels=("PSLC-00001", "PSLC-00002"),
                excluded_genomes=["G_zero"],
            )
            # Arm B swaps cluster order and uses completely different PSLC labels for the same genome sets
            arm_b = _write_synthetic_arm(
                tmp / "arm_b",
                cluster_labels=("PSLC-00020", "PSLC-00010"),
                cluster_membership={"G1": "PSLC-00010", "G2": "PSLC-00010", "G3": "PSLC-00020"},
                cluster_prevalence=[[[1, 0], [2, 1]]],
                cluster_ratio=[[[1.0, 0.0], [1.0, 0.5]]],
                cluster_coverage=[[[0.5], [1.0]]],
                excluded_genomes=["G_zero"],
            )
            diffs = verify_lossless_equivalence(arm_a, arm_b)
            self.assertEqual(diffs, [], f"Expected zero diffs after canonicalizing clusters, got {diffs}")

    def test_relabeled_clusters_with_different_values_fail(self):
        """Negative control: differing PSLC labels with same cluster count MUST NOT skip value comparison."""
        from benchmarks.exact_dedup.run_benchmark import verify_lossless_equivalence

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            arm_a = _write_synthetic_arm(tmp / "arm_a", cluster_labels=("PSLC-00001", "PSLC-00002"))
            arm_b = _write_synthetic_arm(
                tmp / "arm_b",
                cluster_labels=("PSLC-00010", "PSLC-00020"),
                cluster_membership={"G1": "PSLC-00010", "G2": "PSLC-00010", "G3": "PSLC-00020"},
                # Deliberately alter prevalence & coverage while keeping cluster count == 2
                cluster_prevalence=[[[1, 1], [1, 0]]],
                cluster_ratio=[[[0.5, 0.5], [1.0, 0.0]]],
                cluster_coverage=[[[0.75], [0.5]]],
            )
            diffs = verify_lossless_equivalence(arm_a, arm_b)
            joined = "\n".join(diffs)
            self.assertIn("feature.genome_clusters.nc[prevalence]", joined)
            self.assertIn("feature.genome_clusters.nc[prevalence-ratio]", joined)
            self.assertIn("pathway.genome_clusters.nc[coverage]", joined)

    def test_mismatched_cluster_partition_fails(self):
        from benchmarks.exact_dedup.run_benchmark import verify_lossless_equivalence

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            arm_a = _write_synthetic_arm(tmp / "arm_a")
            # Move G2 from cluster 1 to cluster 2 (same count = 2, different genome partition)
            arm_b = _write_synthetic_arm(
                tmp / "arm_b",
                cluster_membership={"G1": "PSLC-00001", "G2": "PSLC-00002", "G3": "PSLC-00002"},
            )
            diffs = verify_lossless_equivalence(arm_a, arm_b)
            self.assertTrue(any("partitions differ" in d for d in diffs), diffs)

    def test_prevalence_ratio_and_excluded_genomes_diffs_caught(self):
        from benchmarks.exact_dedup.run_benchmark import verify_lossless_equivalence

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            arm_a = _write_synthetic_arm(tmp / "arm_a", excluded_genomes=["G_bad_1"])
            arm_b = _write_synthetic_arm(
                tmp / "arm_b",
                cluster_ratio=[[[1.0, 0.25], [1.0, 0.0]]],
                excluded_genomes=["G_bad_2"],
            )
            diffs = verify_lossless_equivalence(arm_a, arm_b)
            joined = "\n".join(diffs)
            self.assertIn("Excluded genome lists differ", joined)
            self.assertIn("feature.genome_clusters.nc[prevalence-ratio]", joined)

    def test_duplicate_cds_identifier_and_record_count_mismatch_rejected(self):
        from benchmarks.exact_dedup.run_benchmark import verify_lossless_equivalence

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            arm_a = _write_synthetic_arm(tmp / "arm_a")
            arm_b = _write_synthetic_arm(tmp / "arm_b")
            # Insert a conflicting earlier duplicate >g1_1 record before the original >g1_1 (4 vs 3 records)
            cds_b = arm_b / "build" / "tethys" / "preprocess" / "cds.fasta.gz"
            with gzip.open(cds_b, "wt", encoding="utf-8") as fh:
                fh.write(">g1_1\nTTTTTT\n>g1_1\nATGAAA\n>g2_1\nATGCCC\n>g3_1\nATGGGG\n")
            diffs = verify_lossless_equivalence(arm_a, arm_b)
            joined = "\n".join(diffs)
            self.assertIn("Duplicate CDS FASTA identifier 'g1_1'", joined)
            self.assertIn("record counts differ: A=3, B=4", joined)


class TestCpuPreflightValidation(unittest.TestCase):
    @unittest.skipUnless(shutil.which("nextflow"), "Nextflow is required for preflight validation tests")
    def test_threads_and_kofam_cpus_preflight_validation(self):
        env = {
            **os.environ,
            "NXF_OFFLINE": "true",
            "NXF_DISABLE_CHECK_LATEST": "true",
        }
        with tempfile.TemporaryDirectory() as tmpdir:
            res_threads = subprocess.run(
                [
                    "nextflow", "run", str(REPO / "main.nf"), "-ansi-log", "false",
                    "-w", str(Path(tmpdir) / "w1"),
                    "--mode", "merge",
                    "--threads", "0",
                    "--outdir", str(Path(tmpdir) / "o1"),
                ],
                cwd=REPO,
                env=env,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=60,
            )
            self.assertNotEqual(res_threads.returncode, 0, res_threads.stdout)
            self.assertIn("--threads must be >= 1", res_threads.stdout)

            res_kofam = subprocess.run(
                [
                    "nextflow", "run", str(REPO / "main.nf"), "-ansi-log", "false",
                    "-w", str(Path(tmpdir) / "w2"),
                    "--mode", "merge",
                    "--kofam_cpus", "-1",
                    "--outdir", str(Path(tmpdir) / "o2"),
                ],
                cwd=REPO,
                env=env,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=60,
            )
            self.assertNotEqual(res_kofam.returncode, 0, res_kofam.stdout)
            self.assertIn("--kofam_cpus must be >= 0", res_kofam.stdout)


if __name__ == "__main__":
    unittest.main()
