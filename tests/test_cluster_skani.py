import csv
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]
CLUSTER_SCRIPT = REPO / "bin" / "edgelist_to_clusters.py"
MANIFEST_SCRIPT = REPO / "bin" / "tethys-build-manifest.py"
CLUSTER_MODULE = REPO / "modules" / "cluster_skani.nf"


def _find_skani() -> str | None:
    found = shutil.which("skani")
    if found:
        return found
    for candidate in sorted((REPO / ".conda").glob("env-*/bin/skani")):
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return str(candidate)
    return None


def _run_cluster(
    edges_text: str,
    identifiers: list[tuple[str, str]],
    *,
    basename: bool = True,
    ani: float = 95.0,
    af: float = 50.0,
    af_mode: str = "relaxed",
    cluster_prefix: str = "PSLC-",
    extra_args: list[str] | None = None,
) -> tuple[subprocess.CompletedProcess[str], list[dict[str, str]], list[dict[str, str]]]:
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        ids_path = tmp / "genome_ids.tsv"
        out_path = tmp / "genome_clusters.tsv"
        rep_path = tmp / "representatives.tsv"
        ids_path.write_text(
            "".join(f"{gid}\t{path}\n" for gid, path in identifiers),
            encoding="utf-8",
        )
        cmd = [
            sys.executable,
            str(CLUSTER_SCRIPT),
            "-t",
            str(ani),
            "-a",
            str(af),
            "--af_mode",
            af_mode,
            "--cluster_prefix",
            cluster_prefix,
            "-o",
            str(out_path),
            "--identifiers",
            str(ids_path),
            "--export_representatives",
            str(rep_path),
        ]
        if basename:
            cmd.append("--basename")
        if extra_args:
            cmd.extend(extra_args)

        proc = subprocess.run(
            cmd,
            input=edges_text,
            text=True,
            capture_output=True,
        )
        clusters: list[dict[str, str]] = []
        reps: list[dict[str, str]] = []
        if proc.returncode == 0 and out_path.is_file():
            with out_path.open(newline="", encoding="utf-8") as fh:
                clusters = list(csv.DictReader(fh, delimiter="\t"))
        if proc.returncode == 0 and rep_path.is_file():
            with rep_path.open(newline="", encoding="utf-8") as fh:
                reps = list(csv.DictReader(fh, delimiter="\t"))
        return proc, clusters, reps


class EdgelistToClustersTests(unittest.TestCase):
    def test_basename_normalizes_full_path_edges_into_single_cluster(self):
        identifiers = [
            ("strain1.fna", "/work/ab/cd/strain1.fna"),
            ("strain2.fna", "/work/ef/gh/strain2.fna"),
        ]
        edges = "/work/ab/cd/strain1.fna\t/work/ef/gh/strain2.fna\t99.0\t88.0\t87.0\n"
        proc, clusters, reps = _run_cluster(edges, identifiers, basename=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(len(clusters), 2, clusters)
        self.assertEqual(
            {(r["cluster_id"], r["member_id"]) for r in clusters},
            {("PSLC-00001", "strain1.fna"), ("PSLC-00001", "strain2.fna")},
        )
        self.assertEqual(len(reps), 1, reps)
        self.assertEqual(reps[0]["cluster_id"], "PSLC-00001")
        self.assertEqual(reps[0]["representative_id"], "strain1.fna")

    def test_af_modes_handle_asymmetric_ref_and_query_alignment_fractions(self):
        identifiers = [
            ("g1.fna", "/a/g1.fna"),
            ("g2.fna", "/b/g2.fna"),
        ]
        # Asymmetric case 1: af_ref < 50, af_query >= 50
        edge_q_high = "/a/g1.fna\t/b/g2.fna\t97.5\t40.0\t80.0\n"
        expectations_q_high = {
            "relaxed": 1,
            "strict": 2,
            "ref": 2,
            "query": 1,
        }
        for mode, expected_n_clusters in expectations_q_high.items():
            proc, clusters, reps = _run_cluster(edge_q_high, identifiers, af_mode=mode)
            self.assertEqual(proc.returncode, 0, f"mode={mode}: {proc.stderr}")
            self.assertEqual(
                len({r["cluster_id"] for r in clusters}),
                expected_n_clusters,
                f"af_mode={mode} q_high got {clusters}",
            )
            self.assertEqual(len(reps), expected_n_clusters)

        # Asymmetric case 2: af_ref >= 50, af_query < 50
        edge_r_high = "/a/g1.fna\t/b/g2.fna\t97.5\t80.0\t40.0\n"
        expectations_r_high = {
            "relaxed": 1,
            "strict": 2,
            "ref": 1,
            "query": 2,
        }
        for mode, expected_n_clusters in expectations_r_high.items():
            proc, clusters, reps = _run_cluster(edge_r_high, identifiers, af_mode=mode)
            self.assertEqual(proc.returncode, 0, f"mode={mode}: {proc.stderr}")
            self.assertEqual(
                len({r["cluster_id"] for r in clusters}),
                expected_n_clusters,
                f"af_mode={mode} r_high got {clusters}",
            )

    def test_invalid_af_mode_rejected(self):
        proc, _, _ = _run_cluster(
            "",
            [("g1.fna", "/a/g1.fna")],
            af_mode="bogus_mode",
        )
        self.assertNotEqual(proc.returncode, 0)

    def test_deterministic_component_and_member_ordering(self):
        ids_a = [
            ("z.fna", "/d/z.fna"),
            ("m.fna", "/d/m.fna"),
            ("c.fna", "/d/c.fna"),
            ("a.fna", "/d/a.fna"),
            ("b.fna", "/d/b.fna"),
        ]
        edges_a = (
            "/d/c.fna\t/d/b.fna\t98.0\t90.0\t90.0\n"
            "/d/z.fna\t/d/a.fna\t96.0\t75.0\t75.0\n"
        )
        ids_b = list(reversed(ids_a))
        edges_b = (
            "/d/a.fna\t/d/z.fna\t96.0\t75.0\t75.0\n"
            "/d/b.fna\t/d/c.fna\t98.0\t90.0\t90.0\n"
        )

        proc_a, cl_a, reps_a = _run_cluster(edges_a, ids_a)
        proc_b, cl_b, reps_b = _run_cluster(edges_b, ids_b)
        self.assertEqual(proc_a.returncode, 0, proc_a.stderr)
        self.assertEqual(proc_b.returncode, 0, proc_b.stderr)
        self.assertEqual(cl_a, cl_b)
        self.assertEqual(reps_a, reps_b)
        self.assertEqual(
            [(r["cluster_id"], r["member_id"]) for r in cl_a],
            [
                ("PSLC-00001", "a.fna"),
                ("PSLC-00001", "z.fna"),
                ("PSLC-00002", "b.fna"),
                ("PSLC-00002", "c.fna"),
                ("PSLC-00003", "m.fna"),
            ],
        )

    def test_rejects_foreign_edge_endpoint_not_in_identifiers(self):
        identifiers = [
            ("g1.fna", "/a/g1.fna"),
            ("g2.fna", "/a/g2.fna"),
        ]
        edges = "/a/g1.fna\t/a/foreign.fna\t99.0\t95.0\t95.0\n"
        proc, _, _ = _run_cluster(edges, identifiers)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("foreign.fna", proc.stderr)

    def test_rejects_duplicate_identifiers(self):
        identifiers = [
            ("g1.fna", "/a/g1.fna"),
            ("g1.fna", "/b/g1.fna"),
        ]
        proc, _, _ = _run_cluster("", identifiers)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("Duplicate", proc.stderr)

    def test_rejects_malformed_edge_rows(self):
        identifiers = [("g1.fna", "/a/g1.fna"), ("g2.fna", "/a/g2.fna")]
        for bad_edges in [
            "/a/g1.fna\t/a/g2.fna\tnot_a_number\t90.0\t90.0\n",
            "/a/g1.fna\t/a/g2.fna\t98.0\n",
            "/a/g1.fna\t/a/g2.fna\t98.0\t90.0\tNaN\n",
        ]:
            proc, _, _ = _run_cluster(bad_edges, identifiers)
            self.assertNotEqual(proc.returncode, 0, f"Expected failure on {bad_edges!r}")

    def test_empty_edgelist_and_self_edge_produce_exact_partition(self):
        identifiers = [
            ("g1.fna", "/a/g1.fna"),
            ("g2.fna", "/a/g2.fna"),
            ("g3.fna", "/a/g3.fna"),
        ]
        proc_empty, cl_empty, _ = _run_cluster("", identifiers)
        self.assertEqual(proc_empty.returncode, 0, proc_empty.stderr)
        self.assertEqual(len(cl_empty), 3)
        self.assertEqual(len({r["cluster_id"] for r in cl_empty}), 3)

        # Transitive chain + self-edge: g1--g2--g3 -> 1 cluster
        edges = (
            "/a/g1.fna\t/a/g1.fna\t100.0\t100.0\t100.0\n"
            "/a/g1.fna\t/a/g2.fna\t96.5\t60.0\t55.0\n"
            "/a/g2.fna\t/a/g3.fna\t96.0\t55.0\t60.0\n"
        )
        proc_chain, cl_chain, reps_chain = _run_cluster(edges, identifiers)
        self.assertEqual(proc_chain.returncode, 0, proc_chain.stderr)
        self.assertEqual(len(cl_chain), 3)
        self.assertEqual({r["cluster_id"] for r in cl_chain}, {"PSLC-00001"})
        self.assertEqual([r["member_id"] for r in cl_chain], ["g1.fna", "g2.fna", "g3.fna"])
        self.assertEqual(len(reps_chain), 1)
        self.assertEqual(reps_chain[0]["representative_id"], "g1.fna")

    def test_real_skani_merges_conspecific_strains_and_feeds_manifest(self):
        skani = _find_skani()
        if not skani:
            self.skipTest("skani executable not available")

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            rng = random.Random(12345)
            seq1 = "".join(rng.choices("ACGT", k=60_000))
            seq2_chars = list(seq1)
            for i in range(0, 60_000, 100):  # ~99% ANI
                seq2_chars[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[seq2_chars[i]]
            seq2 = "".join(seq2_chars)
            seq3 = "".join(rng.choices("ACGT", k=60_000))

            g1 = tmp / "GCF_000000001.1.fna"
            g2 = tmp / "GCF_000000002.1.fna"
            g3 = tmp / "GCF_000000003.1.fna"
            g1.write_text(f">c1\n{seq1}\n", encoding="utf-8")
            g2.write_text(f">c1\n{seq2}\n", encoding="utf-8")
            g3.write_text(f">c1\n{seq3}\n", encoding="utf-8")

            flist = tmp / "genomes.list"
            ids_path = tmp / "genome_ids.tsv"
            skani_out = tmp / "skani_output.tsv"
            flist.write_text(f"{g1.resolve()}\n{g2.resolve()}\n{g3.resolve()}\n", encoding="utf-8")
            ids_path.write_text(
                f"{g1.name}\t{g1.resolve()}\n{g2.name}\t{g2.resolve()}\n{g3.name}\t{g3.resolve()}\n",
                encoding="utf-8",
            )

            subprocess.run(
                [
                    skani,
                    "triangle",
                    "--sparse",
                    "-t",
                    "1",
                    "-o",
                    str(skani_out),
                    "-l",
                    str(flist),
                    "--min-af",
                    "15",
                    "-s",
                    "80",
                    "-c",
                    "125",
                    "-m",
                    "1000",
                    "--ci",
                ],
                check=True,
                capture_output=True,
                text=True,
            )

            # Strip header and keep first 5 columns exactly like modules/cluster_skani.nf
            edge_lines = []
            for idx, line in enumerate(skani_out.read_text(encoding="utf-8").splitlines()):
                if idx == 0 or not line.strip():
                    continue
                edge_lines.append("\t".join(line.split("\t")[:5]))

            clusters_path = tmp / "genome_clusters.tsv"
            reps_path = tmp / "representatives.tsv"
            proc = subprocess.run(
                [
                    sys.executable,
                    str(CLUSTER_SCRIPT),
                    "--basename",
                    "-t",
                    "95",
                    "-a",
                    "50",
                    "--af_mode",
                    "relaxed",
                    "--cluster_prefix",
                    "PSLC-",
                    "-o",
                    str(clusters_path),
                    "--identifiers",
                    str(ids_path),
                    "--export_representatives",
                    str(reps_path),
                ],
                input="\n".join(edge_lines) + ("\n" if edge_lines else ""),
                text=True,
                capture_output=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)

            with clusters_path.open(newline="", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            by_member = {r["member_id"]: r["cluster_id"] for r in rows}
            self.assertEqual(set(by_member.keys()), {g1.name, g2.name, g3.name})
            self.assertEqual(by_member[g1.name], by_member[g2.name])
            self.assertNotEqual(by_member[g1.name], by_member[g3.name])

            # Verify downstream manifest builder receives identical cluster ID for g1 & g2
            prodigal_dir = tmp / "prodigal"
            prodigal_dir.mkdir()
            for stem in ("GCF_000000001.1", "GCF_000000002.1", "GCF_000000003.1"):
                (prodigal_dir / f"{stem}.ffn").write_text(f">{stem}_1\nATGAAA\n", encoding="utf-8")
            manifest_path = tmp / "manifest.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(MANIFEST_SCRIPT),
                    "--genomes_list",
                    str(flist),
                    "--clusters",
                    str(clusters_path),
                    "--prodigal_dir",
                    str(prodigal_dir),
                    "-o",
                    str(manifest_path),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            manifest_rows = list(csv.reader(manifest_path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))
            manifest_clusters = {row[0]: row[3] for row in manifest_rows}
            self.assertEqual(manifest_clusters["GCF_000000001.1"], manifest_clusters["GCF_000000002.1"])
            self.assertNotEqual(manifest_clusters["GCF_000000001.1"], manifest_clusters["GCF_000000003.1"])


class ClusterSkaniModuleTests(unittest.TestCase):
    def test_module_propagates_skani_errors_and_handles_single_genome_cleanly(self):
        source = CLUSTER_MODULE.read_text(encoding="utf-8")
        self.assertNotIn("continuing with empty edge list", source)
        self.assertNotIn("|| {", source)
        self.assertIn("--basename", source)
        self.assertIn("--af_mode relaxed", source)

    @unittest.skipUnless(shutil.which("nextflow"), "Nextflow is required for module workflow tests")
    def test_cluster_skani_fails_when_skani_errors_and_succeeds_for_single_tiny_genome(self):
        # Probe whether Nextflow can initialize in this environment (e.g., cached framework jar)
        probe = subprocess.run(
            ["nextflow", "-version"],
            env={**os.environ, "NXF_OFFLINE": "true", "NXF_DISABLE_CHECK_LATEST": "true"},
            capture_output=True,
            text=True,
            timeout=60,
        )
        if probe.returncode != 0:
            self.skipTest(f"Nextflow cannot run in this environment: {probe.stderr.strip() or probe.stdout.strip()}")

        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir).resolve()
            (root / "modules").mkdir()
            shutil.copy(CLUSTER_MODULE, root / "modules" / "cluster_skani.nf")
            (root / "bin").mkdir()
            shutil.copy(CLUSTER_SCRIPT, root / "bin" / "edgelist_to_clusters.py")
            (root / "bin" / "python").symlink_to(sys.executable)
            (root / "nextflow.config").write_text("process.cpus = 1\n", encoding="utf-8")
            (root / "run_cluster.nf").write_text(
                """nextflow.enable.types = true
include { CLUSTER_SKANI } from './modules/cluster_skani.nf'
params {
  genomes: String = 'genomes/*.fna'
  outdir: String = 'results'
}
workflow {
  files = channel.fromPath(params.genomes).toSortedList()
  CLUSTER_SKANI(files)
}
""",
                encoding="utf-8",
            )

            # Case 1: 2 genomes + failing skani -> must fail (never fall back to singletons)
            gdir2 = root / "two_genomes"
            gdir2.mkdir()
            (gdir2 / "a.fna").write_text(">c1\nACGTACGT\n", encoding="utf-8")
            (gdir2 / "b.fna").write_text(">c1\nACGTACGT\n", encoding="utf-8")
            bad_skani = root / "bin" / "skani"
            bad_skani.write_text("#!/bin/sh\necho 'simulated skani crash' >&2\nexit 17\n", encoding="utf-8")
            bad_skani.chmod(0o755)

            env = {
                **os.environ,
                "PATH": f"{root / 'bin'}:{os.environ.get('PATH', '')}",
                "NXF_OFFLINE": "true",
                "NXF_DISABLE_CHECK_LATEST": "true",
            }
            fail_run = subprocess.run(
                [
                    "nextflow",
                    "run",
                    "run_cluster.nf",
                    "-ansi-log",
                    "false",
                    "--genomes",
                    str(gdir2 / "*.fna"),
                    "--outdir",
                    str(root / "out_fail"),
                ],
                cwd=root,
                env=env,
                capture_output=True,
                text=True,
                timeout=120,
            )
            self.assertNotEqual(fail_run.returncode, 0, fail_run.stdout + fail_run.stderr)

            # Case 2: 1 tiny genome -> bypasses pairwise skani triangle cleanly -> 1 singleton cluster
            gdir1 = root / "one_genome"
            gdir1.mkdir()
            (gdir1 / "sampleA.fna").write_text(">c1\nACGTACGTACGT\n", encoding="utf-8")
            ok_run = subprocess.run(
                [
                    "nextflow",
                    "run",
                    "run_cluster.nf",
                    "-ansi-log",
                    "false",
                    "--genomes",
                    str(gdir1 / "*.fna"),
                    "--outdir",
                    str(root / "out_one"),
                ],
                cwd=root,
                env=env,
                capture_output=True,
                text=True,
                timeout=120,
            )
            self.assertEqual(ok_run.returncode, 0, ok_run.stdout + ok_run.stderr)
            rows = list(
                csv.DictReader(
                    (root / "out_one" / "build" / "clusters" / "genome_clusters.tsv")
                    .read_text(encoding="utf-8")
                    .splitlines(),
                    delimiter="\t",
                )
            )
            self.assertEqual([(r["cluster_id"], r["member_id"]) for r in rows], [("PSLC-00001", "sampleA.fna")])


if __name__ == "__main__":
    unittest.main()
