import csv
import gzip
import hashlib
import json
import os
import shutil
import sqlite3
import stat
import subprocess
import sys
import tempfile
import unittest
from importlib.util import find_spec
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]
PREPROCESS_DEPS = ("pandas", "tqdm", "pyfastx", "pyexeggutor")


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


def _create_synthetic_eggnog_db(db_dir: Path, *, version: str = "5.0.2", mode: str = "diamond") -> None:
    db_dir.mkdir(parents=True, exist_ok=True)
    db_path = db_dir / "eggnog.db"
    if db_path.exists():
        db_path.unlink()
    conn = sqlite3.connect(db_path)
    try:
        conn.execute("CREATE TABLE version (version TEXT)")
        conn.execute("INSERT INTO version (version) VALUES (?)", (version,))
        conn.commit()
    finally:
        conn.close()
    (db_dir / "eggnog.taxa.db").write_bytes(b"SQLite format 3\x00dummy-taxa")
    (db_dir / "eggnog.taxa.db.traverse.pkl").write_bytes(b"dummy-traverse-pkl")
    if mode == "diamond":
        (db_dir / "eggnog_proteins.dmnd").write_bytes(b"DIAMOND_DUMMY_DB_" + version.encode())
    elif mode == "mmseqs":
        mm = db_dir / "mmseqs"
        mm.mkdir(exist_ok=True)
        for suffix in ("", ".dbtype", ".index", ".lookup"):
            (mm / f"mmseqs.db{suffix}").write_bytes(b"MMSEQS_DUMMY_" + version.encode())


class AnnotationParserAndProvenanceTests(unittest.TestCase):
    def setUp(self):
        if str(REPO) not in sys.path:
            sys.path.insert(0, str(REPO))

    def test_eggnog_parser_handles_v201_and_v2112_schemas_and_ascii_kos(self):
        from tethys.annotations import parse_eggnog_annotations

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            # eggNOG-mapper v2.1.12 with ## comments, trailing MD5 column, empty fields, multi-KO, invalid tokens
            v21 = tmp / "sample.emapper.annotations"
            v21.write_text(
                "## Mon Dec 15 10:00:00 2026\n"
                "## emapper-2.1.12\n"
                "#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription\tPreferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\tKEGG_Reaction\tKEGG_rclass\tBRITE\tKEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs\tMD5\n"
                "g1_1\ts1\t1e-50\t200\tOG1\t2|Bacteria\tJ\t\t\t-\t-\tko:K00001, ko:K00002, ko:K00001\t-\t-\t-\t-\t-\t-\t-\t-\t-\tabc123\n"
                "g1_2\ts2\t1e-10\t80\tOG2\t2|Bacteria\tS\tdesc\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\tdef456\n"
                "g1_3\ts3\t1e-30\t120\tOG3\t2|Bacteria\tC\tdesc\t-\t-\t-\tKO:K12345,bad_tok,K٠١٢٣٤\t-\t-\t-\t-\t-\t-\t-\t-\t-\tghi789\n",
                encoding="utf-8",
            )
            kos, stats = parse_eggnog_annotations(v21)
            self.assertEqual(kos, {"g1_1": {"K00001", "K00002"}, "g1_3": {"K12345"}})
            self.assertEqual(stats["detected_tool_version"], "emapper-2.1.12")
            self.assertEqual(stats["dropped_invalid_tokens"], 2)  # bad_tok + non-ASCII Arabic digits

            # eggNOG-mapper v2.0.1 with single-# metadata lines and #query_name header + gzipped
            v20 = tmp / "legacy_eggNOG.tsv.gz"
            with gzip.open(v20, "wt", encoding="utf-8") as fh:
                fh.write(
                    "# emapper-2.0.1\n"
                    "#query_name\tseed_eggNOG_ortholog\tseed_ortholog_evalue\tseed_ortholog_score\tbest_tax_level\tPreferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\n"
                    "mgyg_1\tseed1\t1e-20\t99\tBacteria\t-\t-\t-\tko:K00100\t-\n"
                )
            kos20, stats20 = parse_eggnog_annotations(v20)
            self.assertEqual(kos20, {"mgyg_1": {"K00100"}})
            self.assertEqual(stats20["detected_tool_version"], "emapper-2.0.1")

    def test_eggnog_parser_distinguishes_zero_hits_from_malformed_or_truncated(self):
        from tethys.annotations import parse_eggnog_annotations

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            # Genuine zero-hit file (header present, 0 rows)
            no_hit = tmp / "no_hit.emapper.annotations"
            no_hit.write_text("## emapper-2.1.12\n#query\tseed_ortholog\tKEGG_ko\n", encoding="utf-8")
            kos, stats = parse_eggnog_annotations(no_hit)
            self.assertEqual(kos, {})
            self.assertEqual(stats["rows_parsed"], 0)

            # Malformed-only file (no header at all) -> must raise
            bad = tmp / "bad.tsv"
            bad.write_text("not_a_header\tfoo\tbar\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                parse_eggnog_annotations(bad)

            # Truncated data row -> must raise
            trunc = tmp / "trunc.tsv"
            trunc.write_text("#query\tseed_ortholog\tKEGG_ko\ngene1\tonly_two_cols\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                parse_eggnog_annotations(trunc)

            # Duplicate ambiguous KEGG_ko header -> must raise
            dup_hdr = tmp / "dup.tsv"
            dup_hdr.write_text("#query\tKEGG_ko\tKEGG_ko\ngene1\tK00001\tK00002\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                parse_eggnog_annotations(dup_hdr)

            # Empty 0-byte eggNOG file -> must raise (not silent zero-hit)
            empty = tmp / "empty.emapper.annotations"
            empty.write_text("", encoding="utf-8")
            with self.assertRaises(ValueError):
                parse_eggnog_annotations(empty)

            # Repeated #query header mid-body -> must raise
            rep_hdr = tmp / "rep.emapper.annotations"
            rep_hdr.write_text("#query\tKEGG_ko\ng1\tko:K00001\n#query\tKEGG_ko\ng2\tko:K00002\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                parse_eggnog_annotations(rep_hdr)

            # Uncommented mid-file schema change -> must raise
            uncommented_hdr = tmp / "uncommented_schema.emapper.annotations"
            uncommented_hdr.write_text(
                "query\tKEGG_ko\ng1\tko:K00001\nquery\tseed_ortholog\tKEGG_ko\ng2\ts1\tko:K00002\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                parse_eggnog_annotations(uncommented_hdr)

            # Malformed-only KO tokens (zero valid KOs, >0 invalid) -> must raise
            bad_toks = tmp / "bad_toks.emapper.annotations"
            bad_toks.write_text("#query\tKEGG_ko\ng1\tNOT_A_KO\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                parse_eggnog_annotations(bad_toks)

    def test_kofamscan_detail_parser_ignores_unstarred_k_prefixed_genes(self):
        from tethys.annotations import parse_kofamscan_detail_tsv, parse_pykofamsearch_tsv

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            detail = tmp / "g1.kofam.tsv"
            detail.write_text(
                "#\tgene name\tKO\tthrshld\tscore\tE-value\tKO definition\n"
                "*\tg1_1\tK00001\t100.0\t150.0\t1e-40\tdesc\n"
                "\tK00009\tK00002\t100.0\t20.0\t0.5\tunstarred hit whose gene starts with K\n"
                "*\tK00009\tK00003\t100.0\t120.0\t1e-30\tstarred hit whose gene starts with K\n",
                encoding="utf-8",
            )
            kos, _ = parse_kofamscan_detail_tsv(detail)
            self.assertEqual(kos, {"g1_1": {"K00001"}, "K00009": {"K00003"}})

            pykofam = tmp / "g1.pykofam.tsv"
            pykofam.write_text("target\tK00001\t100.0\t150.0\t1e-40\ng1_1\tK00002\t100.0\t150.0\t1e-40\n", encoding="utf-8")
            pk_kos, _ = parse_pykofamsearch_tsv(pykofam)
            # Gene literally named 'target' with valid KO in col 2 must NOT be dropped as header
            self.assertEqual(pk_kos, {"target": {"K00001"}, "g1_1": {"K00002"}})

    def test_eggnog_extra_args_allowlist(self):
        from tethys.annotations import validate_eggnog_extra_args

        self.assertEqual(
            validate_eggnog_extra_args("--sensmode fast --evalue 1e-5 --report_orthologs"),
            ["--sensmode", "fast", "--evalue", "1e-5", "--report_orthologs"],
        )
        for forbidden in [
            "-i other.faa",
            "--data_dir /tmp/other",
            "--cpu 64",
            "-m mmseqs",
            "-o hack",
            "--output_dir /tmp",
            "--no_file_comments",
            "--sensmode fast; rm -rf /",
        ]:
            with self.assertRaises(ValueError, msg=f"Should reject {forbidden!r}"):
                validate_eggnog_extra_args(forbidden)

    def test_db_provenance_fast_vs_full_checksum_and_sqlite_version(self):
        from tethys.annotations import compute_db_provenance, compute_file_fingerprint

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            db_dir = tmp / "eggnog_db"
            _create_synthetic_eggnog_db(db_dir, version="5.0.2", mode="diamond")

            prov = compute_db_provenance(db_dir, backend="eggnog", mode="diamond", full_checksum=False)
            self.assertEqual(prov["db_version"], "5.0.2")
            self.assertEqual(prov["db_checksum_mode"], "sha256")
            self.assertTrue(prov["db_checksum"].startswith("sha256:"))

            # Verify fast sampled fingerprint mode triggers above threshold and changes when middle/end edits
            big = tmp / "big.bin"
            big.write_bytes(b"A" * 4096 + b"B" * 4096 + b"C" * 4096)
            h_fast_1, mode_fast = compute_file_fingerprint(big, full=False, small_threshold=1024, slice_bytes=128)
            h_full_1, mode_full = compute_file_fingerprint(big, full=True, small_threshold=1024, slice_bytes=128)
            self.assertEqual(mode_fast, "sha256-fast-v1")
            self.assertEqual(mode_full, "sha256")
            self.assertEqual(h_full_1, hashlib.sha256(big.read_bytes()).hexdigest())
            self.assertNotEqual(h_fast_1, h_full_1)

            # Missing taxonomy traverse.pkl must fail validation
            (db_dir / "eggnog.taxa.db.traverse.pkl").unlink()
            with self.assertRaises(FileNotFoundError):
                compute_db_provenance(db_dir, backend="eggnog", mode="diamond")

            # Corrupt SQLite eggnog.db must fail (not silently return 'unknown')
            (db_dir / "eggnog.taxa.db.traverse.pkl").write_bytes(b"ok")
            (db_dir / "eggnog.db").write_bytes(b"NOT_A_SQLITE_DB")
            with self.assertRaises((ValueError, sqlite3.DatabaseError)):
                compute_db_provenance(db_dir, backend="eggnog", mode="diamond")

            # KOfam provenance hashes actual HMM bytes (same-size edit changes checksum)
            kdb = tmp / "kofam_real"
            (kdb / "profiles").mkdir(parents=True)
            (kdb / "ko_list").write_text("knum\tthreshold\nK00001\t100.0\n", encoding="utf-8")
            (kdb / "profiles" / "K00001.hmm").write_bytes(b"HMMER3/f [3.3.2]\nAAAA\n")
            kp1 = compute_db_provenance(kdb, backend="kofamscan", full_checksum=True)
            (kdb / "profiles" / "K00001.hmm").write_bytes(b"HMMER3/f [3.3.2]\nBBBB\n")
            kp2 = compute_db_provenance(kdb, backend="kofamscan", full_checksum=True)
            self.assertNotEqual(kp1["db_checksum"], kp2["db_checksum"])


class ClusterAndMergeCliTests(unittest.TestCase):
    def test_exact_clustering_normalizes_stops_detects_collisions_and_propagates_kos(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            faa_dir = tmp / "faa"
            faa_dir.mkdir()
            # g1_1 and g2_1 have identical AA sequence (one with trailing '*', one without)
            (faa_dir / "g1.faa").write_text(">g1_1 desc\nMKTLLV*\n>g1_2\nMAAAAA*\n", encoding="utf-8")
            (faa_dir / "g2.faa").write_text(">g2_1\nMKTLLV\n>g2_2\nMCCCCC*\n", encoding="utf-8")

            cl_out = tmp / "cluster_out"
            subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-cluster-proteins.py"),
                    "--faa_files",
                    str(faa_dir / "g1.faa"),
                    str(faa_dir / "g2.faa"),
                    "--mode",
                    "exact",
                    "--chunk_size",
                    "2",
                    "-o",
                    str(cl_out),
                ],
                check=True,
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )

            stats = json.loads((cl_out / "cluster_stats.json").read_text(encoding="utf-8"))
            self.assertEqual(stats["mode"], "exact")
            self.assertEqual(stats["tool"], "exact-sequence-dedup")
            self.assertEqual(stats["chunk_size"], 2)
            self.assertEqual(stats["input_proteins"], 4)
            self.assertEqual(stats["representative_proteins"], 3)
            chunks = sorted((cl_out / "chunks").glob("rep_chunk_*.faa"))
            self.assertEqual(len(chunks), 2)  # 3 reps split into chunks of 2 -> 2 chunks (2 + 1)

            # Mock eggNOG annotation on representatives only: g1_1 gets K00001+K00002, g2_2 gets K00003
            eggnog_raw = tmp / "reps.emapper.annotations"
            eggnog_raw.write_text(
                "## emapper-2.1.12\n"
                "#query\tseed_ortholog\tKEGG_ko\n"
                "g1_1\ts1\tko:K00001,ko:K00002\n"
                "g1_2\ts2\t-\n"
                "g2_2\ts3\tko:K00003\n",
                encoding="utf-8",
            )
            merged_ko = tmp / "annotations.tsv.gz"
            merged_meta = tmp / "annotation_metadata.json"
            subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-merge-annotations.py"),
                    "--backend",
                    "eggnog",
                    "--annotations",
                    str(eggnog_raw),
                    "--gene_inventory",
                    str(cl_out / "gene_inventory.tsv.gz"),
                    "--protein_clusters",
                    str(cl_out / "protein_clusters.tsv.gz"),
                    "--cluster_stats",
                    str(cl_out / "cluster_stats.json"),
                    "--out_annotations",
                    str(merged_ko),
                    "--out_metadata",
                    str(merged_meta),
                ],
                check=True,
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )

            with gzip.open(merged_ko, "rt", encoding="utf-8") as fh:
                rows = [line.strip().split("\t") for line in fh if line.strip()]
            self.assertEqual(rows[0], ["id_gene", "id_feature"])
            pairs = set(map(tuple, rows[1:]))
            # g2_1 MUST inherit K00001 and K00002 from representative g1_1!
            self.assertEqual(
                pairs,
                {
                    ("g1_1", "K00001"),
                    ("g1_1", "K00002"),
                    ("g2_1", "K00001"),
                    ("g2_1", "K00002"),
                    ("g2_2", "K00003"),
                },
            )
            meta = json.loads(merged_meta.read_text(encoding="utf-8"))
            self.assertEqual(meta["annotation_backend"], "eggnog")
            self.assertTrue(meta["annotation_provenance"]["protein_clustering"]["enabled"])
            self.assertEqual(meta["annotation_provenance"]["protein_clustering"]["representative_proteins"], 3)

            # Foreign hit ID not in protein_clusters -> must fail fast
            bad_raw = tmp / "foreign.emapper.annotations"
            bad_raw.write_text("#query\tKEGG_ko\nforeign_gene\tK00001\n", encoding="utf-8")
            bad_proc = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-merge-annotations.py"),
                    "--backend",
                    "eggnog",
                    "--annotations",
                    str(bad_raw),
                    "--gene_inventory",
                    str(cl_out / "gene_inventory.tsv.gz"),
                    "--protein_clusters",
                    str(cl_out / "protein_clusters.tsv.gz"),
                    "--out_annotations",
                    str(tmp / "bad.tsv.gz"),
                    "--out_metadata",
                    str(tmp / "bad.json"),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(bad_proc.returncode, 0)
            self.assertIn("foreign_gene", bad_proc.stderr)

            # Per-chunk ownership: report with rep belonging to a different chunk must fail
            wrong_chunk = tmp / "rep_chunk_0001.emapper.annotations"
            wrong_chunk.write_text("#query\tKEGG_ko\ng2_2\tK00003\n", encoding="utf-8")
            p_wrong_chunk = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-merge-annotations.py"),
                    "--backend", "eggnog",
                    "--annotations", str(wrong_chunk),
                    "--gene_inventory", str(cl_out / "gene_inventory.tsv.gz"),
                    "--protein_clusters", str(cl_out / "protein_clusters.tsv.gz"),
                    "--chunk_reps", str(cl_out / "chunk_reps.tsv"),
                    "--strict_report_ownership",
                    "--out_annotations", str(tmp / "wc.tsv.gz"),
                    "--out_metadata", str(tmp / "wc.json"),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(p_wrong_chunk.returncode, 0)
            self.assertIn("not belonging to chunk", p_wrong_chunk.stderr)

            # Per-genome ownership (unclustered): g2's gene appearing inside g1's report must fail
            wrong_g1 = tmp / "g1.emapper.annotations"
            wrong_g1.write_text("#query\tKEGG_ko\ng2_2\tK00003\n", encoding="utf-8")
            ok_g2 = tmp / "g2.emapper.annotations"
            ok_g2.write_text("#query\tKEGG_ko\ng2_2\tK00003\n", encoding="utf-8")
            p_wrong_genome = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-merge-annotations.py"),
                    "--backend", "eggnog",
                    "--annotations", str(wrong_g1), str(ok_g2),
                    "--faa_files", str(faa_dir / "g1.faa"), str(faa_dir / "g2.faa"),
                    "--strict_report_ownership",
                    "--out_annotations", str(tmp / "wg.tsv.gz"),
                    "--out_metadata", str(tmp / "wg.json"),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(p_wrong_genome.returncode, 0)
            self.assertIn("not belonging to genome 'g1'", p_wrong_genome.stderr)

            # Empty .faa (0 CDSs) + report claiming foreign gene 'other' -> must fail even if 'other' is in MGnify!
            empty_faa = tmp / "e.faa"
            empty_faa.write_text("", encoding="utf-8")
            bad_empty_rep = tmp / "e.emapper.annotations"
            bad_empty_rep.write_text("#query\tKEGG_ko\nother\tK00001\n", encoding="utf-8")
            p_empty_owner = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-merge-annotations.py"),
                    "--backend", "eggnog",
                    "--annotations", str(bad_empty_rep),
                    "--faa_files", str(empty_faa),
                    "--strict_report_ownership",
                    "--out_annotations", str(tmp / "we.tsv.gz"),
                    "--out_metadata", str(tmp / "we.json"),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(p_empty_owner.returncode, 0)
            self.assertIn("not belonging to genome 'e'", p_empty_owner.stderr)

    def test_clustering_rejects_intra_and_cross_genome_duplicate_gene_ids(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            # Cross-genome collision (even on unannotated proteins)
            g1 = tmp / "g1.faa"
            g2 = tmp / "g2.faa"
            g1.write_text(">contig_1_1\nMKTLLV*\n", encoding="utf-8")
            g2.write_text(">contig_1_1\nMAAAAA*\n", encoding="utf-8")
            proc = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-cluster-proteins.py"),
                    "--faa_files",
                    str(g1),
                    str(g2),
                    "--mode",
                    "exact",
                    "-o",
                    str(tmp / "out1"),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("contig_1_1", proc.stderr)

            # Intra-genome collision
            g3 = tmp / "g3.faa"
            g3.write_text(">dup_1\nMKTLLV*\n>dup_1\nMAAAAA*\n", encoding="utf-8")
            proc2 = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-cluster-proteins.py"),
                    "--faa_files",
                    str(g3),
                    "--mode",
                    "exact",
                    "-o",
                    str(tmp / "out2"),
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(proc2.returncode, 0)
            self.assertIn("dup_1", proc2.stderr)

    def test_linclust_mode_uses_opaque_ids_and_enforces_total_partition(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            mock_bin = tmp / "bin"
            mock_bin.mkdir()
            # Mock mmseqs that records opaque IDs and clusters first two proteins together + singleton 3rd
            mmseqs = mock_bin / "mmseqs"
            mmseqs.write_text(
                f"#!{sys.executable}\n"
                "import sys\nfrom pathlib import Path\n"
                "cmd = sys.argv[1]\n"
                "if cmd == 'version':\n"
                "    print('mock-mmseqs-15.6f452')\n"
                "elif cmd == 'createdb':\n"
                "    faa, db = Path(sys.argv[2]), Path(sys.argv[3])\n"
                "    ids = [l[1:].split()[0] for l in faa.read_text().splitlines() if l.startswith('>')]\n"
                "    assert all(i.startswith('P') and i[1:].isdigit() for i in ids), ids\n"
                "    db.write_text('\\n'.join(ids) + '\\n')\n"
                "elif cmd == 'linclust':\n"
                "    db, clu = Path(sys.argv[2]), Path(sys.argv[3])\n"
                "    ids = db.read_text().splitlines()\n"
                "    clu.write_text(f'{ids[0]}\\t{ids[0]}\\n{ids[0]}\\t{ids[1]}\\n{ids[2]}\\t{ids[2]}\\n')\n"
                "elif cmd == 'createtsv':\n"
                "    clu, out = Path(sys.argv[4]), Path(sys.argv[5])\n"
                "    out.write_text(clu.read_text())\n",
                encoding="utf-8",
            )
            mmseqs.chmod(0o755)

            g1 = tmp / "g1.faa"
            g2 = tmp / "g2.faa"
            g1.write_text(">gene:a|1\nMKTLLV*\n>gene:a|2\nMAAAAA*\n", encoding="utf-8")
            g2.write_text(">gene:b|1\nMKTLLW*\n", encoding="utf-8")

            out_dir = tmp / "linclust_out"
            subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-cluster-proteins.py"),
                    "--faa_files",
                    str(g1),
                    str(g2),
                    "--mode",
                    "linclust",
                    "--min_seq_id",
                    "0.9",
                    "--cov",
                    "0.8",
                    "--cov_mode",
                    "0",
                    "--mmseqs_executable",
                    str(mmseqs),
                    "-o",
                    str(out_dir),
                ],
                check=True,
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )
            stats = json.loads((out_dir / "cluster_stats.json").read_text(encoding="utf-8"))
            self.assertEqual(stats["mode"], "linclust")
            self.assertEqual(stats["tool_version"], "mock-mmseqs-15.6f452")
            self.assertEqual(stats["input_proteins"], 3)
            self.assertEqual(stats["representative_proteins"], 2)
            with gzip.open(out_dir / "protein_clusters.tsv.gz", "rt", encoding="utf-8") as fh:
                rows = [l.strip().split("\t") for l in fh if l.strip()]
            self.assertEqual(rows[0], ["rep_id", "member_id"])
            # Original special-character gene IDs restored cleanly
            self.assertEqual({r[1] for r in rows[1:]}, {"gene:a|1", "gene:a|2", "gene:b|1"})


@unittest.skipUnless(all(find_spec(dep) for dep in PREPROCESS_DEPS), "Preprocess dependencies required")
class PreprocessHardeningTests(unittest.TestCase):
    def test_preprocess_preserves_literal_ids_rejects_collisions_and_stages_metadata(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            asm1 = tmp / "001.fna"
            asm2 = tmp / "NA.fna"
            asm3 = tmp / "empty.fna"
            asm1.write_text(">c1\nATGAAA\n", encoding="utf-8")
            asm2.write_text(">c1\nATGCCC\n", encoding="utf-8")
            asm3.write_text(">c1\nATGTTT\n", encoding="utf-8")

            ffn1 = tmp / "001.ffn"
            ffn2 = tmp / "NA.ffn"
            ffn3 = tmp / "empty.ffn"
            ffn1.write_text(">g001_1\nATGAAA\n", encoding="utf-8")
            ffn2.write_text(">gNA_1\nATGCCC\n", encoding="utf-8")
            ffn3.write_text("", encoding="utf-8")  # 0-byte FFN must not crash pyfastx

            manifest = tmp / "manifest.tsv"
            manifest.write_text(
                f"001\t{asm1}\t{ffn1}\tPSLC-00001\n"
                f"NA\t{asm2}\t{ffn2}\tPSLC-00002\n"
                f"empty\t{asm3}\t{ffn3}\tPSLC-00003\n",
                encoding="utf-8",
            )
            ann = tmp / "annotations.tsv.gz"
            with gzip.open(ann, "wt", encoding="utf-8") as fh:
                fh.write("id_gene\tid_feature\ng001_1\tK00001\ngNA_1\tK00002\n")

            meta_in = tmp / "meta.json"
            meta_in.write_text(json.dumps({"annotation_backend": "eggnog", "annotation_provenance": {"backend": "eggnog"}}))

            out_dir = tmp / "preprocess"
            subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-preprocess.py"),
                    "-i",
                    str(manifest),
                    "-a",
                    str(ann),
                    "-o",
                    str(out_dir),
                    "--annotation_format",
                    "custom",
                    "--annotation_metadata",
                    str(meta_in),
                    "--strict_annotations",
                ],
                check=True,
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )

            # Literal IDs '001' and 'NA' preserved; 'empty' excluded
            with gzip.open(out_dir / "genomes.tsv.gz", "rt", encoding="utf-8") as fh:
                retained = [l.strip().split("\t")[0] for l in fh if l.strip()]
            self.assertEqual(retained, ["001", "NA"])
            excluded = (out_dir / "genomes_excluded.list").read_text(encoding="utf-8").splitlines()
            self.assertEqual(excluded, ["empty"])

            # annotation_metadata.json copied BEFORE md5hashes.json computed
            self.assertTrue((out_dir / "annotation_metadata.json").is_file())
            md5s = json.loads((out_dir / "md5hashes.json").read_text(encoding="utf-8"))
            self.assertTrue(any(k.endswith("annotation_metadata.json") for k in md5s), md5s)

            # Duplicate id_gene across genomes (even unannotated) must fail fast
            ffn2.write_text(">g001_1\nATGCCC\n", encoding="utf-8")
            dup_proc = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-preprocess.py"),
                    "-i",
                    str(manifest),
                    "-a",
                    str(ann),
                    "-o",
                    str(tmp / "preprocess_dup"),
                    "--annotation_format",
                    "custom",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(dup_proc.returncode, 0)
            self.assertIn("g001_1", dup_proc.stderr + dup_proc.stdout)

            # Strict annotations rejects orphan KO call
            ffn2.write_text(">gNA_1\nATGCCC\n", encoding="utf-8")
            with gzip.open(ann, "wt", encoding="utf-8") as fh:
                fh.write("id_gene\tid_feature\ng001_1\tK00001\norphan_gene\tK00099\n")
            orphan_proc = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "bin" / "tethys-preprocess.py"),
                    "-i",
                    str(manifest),
                    "-a",
                    str(ann),
                    "-o",
                    str(tmp / "preprocess_orphan"),
                    "--annotation_format",
                    "custom",
                    "--strict_annotations",
                ],
                env={**os.environ, "PYTHONPATH": str(REPO)},
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(orphan_proc.returncode, 0)
            self.assertIn("orphan_gene", orphan_proc.stderr + orphan_proc.stdout)


class AnnotationWorkflowTests(unittest.TestCase):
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

        # Keep resource footprint minimal for fast offline test execution
        self.local_cfg = self.root / "test_override.config"
        self.local_cfg.write_text("process.cpus = 1\nprocess.memory = '1 GB'\nprocess.resourceLimits = [ cpus: 1, memory: 2.GB ]\n", encoding="utf-8")

    def _install_mock_build_tools(self):
        scripts = self.root / "bin"
        # Mock pyrodigal emitting real genome-unique protein/CDS IDs where g1_1 and g2_1 share identical AA seq
        (scripts / "pyrodigal").write_text(
            f"#!{sys.executable}\n"
            "import sys\nfrom pathlib import Path\n"
            "inp = Path(sys.argv[sys.argv.index('-i') + 1])\n"
            "faa = Path(sys.argv[sys.argv.index('-a') + 1])\n"
            "ffn = Path(sys.argv[sys.argv.index('-d') + 1])\n"
            "gid = inp.stem\n"
            "if gid == 'zero_ko':\n"
            "    faa.write_text(f'>{gid}_1\\nMZZZZZ*\\n')\n"
            "    ffn.write_text(f'>{gid}_1\\nATGTTTTTT\\n')\n"
            "else:\n"
            "    faa.write_text(f'>{gid}_1\\nMKTLLV*\\n>{gid}_2\\nM{gid.upper()[:4]}AA*\\n')\n"
            "    ffn.write_text(f'>{gid}_1\\nATGAAAACC\\n>{gid}_2\\nATGGGGCCC\\n')\n"
            "print('##gff-version 3')\n",
            encoding="utf-8",
        )
        (scripts / "pyrodigal").chmod(0o755)

        (scripts / "skani").write_text(
            "#!/bin/sh\n"
            "while [ $# -gt 0 ]; do\n"
            "  if [ \"$1\" = \"-o\" ]; then out=\"$2\"; shift; fi\n"
            "  shift\n"
            "done\n"
            "printf 'Ref_file\\tQuery_file\\tANI\\tAlign_fraction_ref\\tAlign_fraction_query\\n' > \"$out\"\n",
            encoding="utf-8",
        )
        (scripts / "skani").chmod(0o755)

        # Mock emapper.py verifying --data_dir, recording input query IDs, emitting real KO annotations
        (scripts / "emapper.py").write_text(
            f"#!{sys.executable}\n"
            "import sys\nfrom pathlib import Path\n"
            "if '--version' in sys.argv:\n"
            "    print('emapper-2.1.12')\n"
            "    sys.exit(0)\n"
            "inp = Path(sys.argv[sys.argv.index('-i') + 1])\n"
            "out_prefix = sys.argv[sys.argv.index('-o') + 1]\n"
            "out_dir = Path(sys.argv[sys.argv.index('--output_dir') + 1])\n"
            "db_dir = Path(sys.argv[sys.argv.index('--data_dir') + 1])\n"
            "assert (db_dir / 'eggnog.db').is_file() or (db_dir / '.stub').is_file()\n"
            "out_dir.mkdir(parents=True, exist_ok=True)\n"
            "ids = [l[1:].split()[0] for l in inp.read_text().splitlines() if l.startswith('>')]\n"
            "lines = ['## emapper-2.1.12', '#query\\tseed_ortholog\\tKEGG_ko']\n"
            "for q in ids:\n"
            "    if q.startswith('zero_ko'):\n"
            "        lines.append(f'{q}\\ts0\\t-')\n"
            "    elif q.endswith('_1'):\n"
            "        lines.append(f'{q}\\ts1\\tko:K00001,ko:K00002')\n"
            "    else:\n"
            "        lines.append(f'{q}\\ts2\\tko:K00003')\n"
            "(out_dir / f'{out_prefix}.emapper.annotations').write_text('\\n'.join(lines) + '\\n')\n",
            encoding="utf-8",
        )
        (scripts / "emapper.py").chmod(0o755)

        # Mock checkm2 verifying it receives ALL unclustered per-genome FAAs
        (scripts / "checkm2").write_text(
            f"#!{sys.executable}\n"
            "import sys\nfrom pathlib import Path\n"
            "if sys.argv[1] == 'predict':\n"
            "    in_dir = Path(sys.argv[sys.argv.index('-i') + 1])\n"
            "    out_dir = Path(sys.argv[sys.argv.index('-o') + 1])\n"
            "    out_dir.mkdir(parents=True, exist_ok=True)\n"
            "    faas = sorted(p.name for p in in_dir.glob('*.faa'))\n"
            "    (out_dir / 'quality_report.tsv').write_text('\\n'.join(faas) + '\\n')\n",
            encoding="utf-8",
        )
        (scripts / "checkm2").chmod(0o755)

        # Lightweight preprocess & index shims that exercise real metadata + KO propagation without requiring pyfastx/salmon
        (scripts / "tethys-preprocess.py").write_text(
            f"#!{sys.executable}\n"
            "import argparse, csv, gzip, json, shutil\nfrom pathlib import Path\n"
            "p = argparse.ArgumentParser()\n"
            "p.add_argument('-i', '--input', required=True)\n"
            "p.add_argument('-a', '--annotations', required=True)\n"
            "p.add_argument('-o', '--output_directory', required=True)\n"
            "p.add_argument('-f', '--annotation_format', default='pykofamsearch')\n"
            "p.add_argument('--annotation_metadata', default=None)\n"
            "p.add_argument('--strict_annotations', action='store_true')\n"
            "p.add_argument('--index_all_cds', action='store_true')\n"
            "args = p.parse_args()\n"
            "out = Path(args.output_directory); out.mkdir(parents=True, exist_ok=True)\n"
            "ko_map = {}\n"
            "with gzip.open(args.annotations, 'rt') as fh:\n"
            "    for idx, line in enumerate(fh):\n"
            "        if idx == 0 or not line.strip(): continue\n"
            "        g, k = line.strip().split('\\t')[:2]\n"
            "        ko_map.setdefault(g, set()).add(k)\n"
            "retained = []\n"
            "with open(args.input) as fh, gzip.open(out / 'feature_mapping.tsv.gz', 'wt') as fm:\n"
            "    for row in csv.reader(fh, delimiter='\\t'):\n"
            "        gid, asm, cds = row[0], row[1], row[2]\n"
            "        has_ko = False\n"
            "        for l in Path(cds).read_text().splitlines():\n"
            "            if l.startswith('>'):\n"
            "                gene = l[1:].split()[0]\n"
            "                if gene in ko_map:\n"
            "                    has_ko = True\n"
            "                    fm.write(f'{gene}\\t{sorted(ko_map[gene])}\\t{gid}\\n')\n"
            "        if has_ko: retained.append((gid, asm))\n"
            "with gzip.open(out / 'genomes.tsv.gz', 'wt') as gf:\n"
            "    for gid, asm in retained: gf.write(f'{gid}\\t{asm}\\n')\n"
            "with gzip.open(out / 'cds.fasta.gz', 'wt') as cf: cf.write('>ok\\nATG\\n')\n"
            "if args.annotation_metadata:\n"
            "    shutil.copyfile(args.annotation_metadata, out / 'annotation_metadata.json')\n",
            encoding="utf-8",
        )

        (scripts / "tethys-index.py").write_text(
            f"#!{sys.executable}\n"
            "import argparse, json\nfrom pathlib import Path\n"
            "p = argparse.ArgumentParser()\n"
            "p.add_argument('-f', '--fasta')\n"
            "p.add_argument('-m', '--feature_mapping')\n"
            "p.add_argument('-g', '--genomes')\n"
            "p.add_argument('-d', '--index_directory', required=True)\n"
            "p.add_argument('-p', '--n_jobs', type=int, default=1)\n"
            "p.add_argument('--pathway_database', default=None)\n"
            "p.add_argument('--annotation_metadata', default=None)\n"
            "args, _ = p.parse_known_args()\n"
            "idx = Path(args.index_directory); idx.mkdir(parents=True, exist_ok=False)\n"
            "cfg = {'contains_pathways': False, 'contains_genome_cluster_mapping': True}\n"
            "if args.annotation_metadata:\n"
            "    cfg.update(json.loads(Path(args.annotation_metadata).read_text()))\n"
            "(idx / 'config.json').write_text(json.dumps(cfg, indent=2))\n",
            encoding="utf-8",
        )

    def _run_nf(self, *args, expected_error: str | None = None):
        arg_list = list(args)
        if "--pathway_db" not in arg_list and ("build" in arg_list or "all" in arg_list):
            pw = self.root / "pathway_stub.pkl.gz"
            if not pw.exists():
                pw.write_bytes(b"stub-pathway")
            arg_list.extend(["--pathway_db", str(pw)])
        env = {
            **os.environ,
            "PATH": f"{self.root / 'bin'}:{os.environ.get('PATH', '')}",
            "NXF_OFFLINE": "true",
            "NXF_DISABLE_CHECK_LATEST": "true",
        }
        res = subprocess.run(
            ["nextflow", "run", "main.nf", "-c", str(self.local_cfg), "-ansi-log", "false", *arg_list],
            cwd=self.root,
            env=env,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=180,
        )
        if expected_error:
            self.assertNotEqual(res.returncode, 0, res.stdout)
            self.assertIn(expected_error, res.stdout)
        else:
            self.assertEqual(res.returncode, 0, res.stdout)
        return res

    def test_eggnog_clustered_exact_propagates_kos_preserves_checkm2_and_invalidates_resume(self):
        self._install_mock_build_tools()
        gdir = self.root / "genomes"
        gdir.mkdir()
        (gdir / "g1.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")
        (gdir / "g2.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")
        (gdir / "zero_ko.fna").write_text(">c1\nATGTTT\n", encoding="utf-8")

        eggnog_db = self.root / "eggnog_db"
        _create_synthetic_eggnog_db(eggnog_db, version="5.0.2", mode="diamond")
        checkm2_db = self.root / "checkm2" / "CheckM2_database"
        checkm2_db.mkdir(parents=True)
        (checkm2_db / "uniref.dmnd").write_text("dmnd", encoding="utf-8")

        outdir = self.root / "res_eggnog"
        self._run_nf(
            "--mode", "build",
            "--genomes_dir", str(gdir),
            "--annotation_backend", "eggnog",
            "--eggnog_db", str(eggnog_db),
            "--cluster_proteins", "true",
            "--protein_clustering_mode", "exact",
            "--annotation_chunk_size", "2",
            "--checkm2_db", str(checkm2_db.parent),
            "--outdir", str(outdir),
            "-with-trace", "run1.tsv",
        )

        # Check index/config.json records eggnog backend, DB version, checksum, and clustering stats
        cfg = json.loads((outdir / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertEqual(cfg["annotation_backend"], "eggnog")
        self.assertEqual(cfg["annotation_provenance"]["db_version"], "5.0.2")
        self.assertTrue(cfg["annotation_provenance"]["db_checksum"].startswith("sha256:"))
        cl_meta = cfg["annotation_provenance"]["protein_clustering"]
        self.assertTrue(cl_meta["enabled"])
        self.assertEqual(cl_meta["mode"], "exact")
        self.assertEqual(cl_meta["input_proteins"], 5)  # g1(2) + g2(2) + zero_ko(1)
        self.assertEqual(cl_meta["representative_proteins"], 4)  # g1_1 == g2_1 collapsed

        # Check propagated KO annotations contain BOTH g1_1 and g2_1 (preserving per-genome resolution)
        with gzip.open(outdir / "build/tethys/annotations.tsv.gz", "rt", encoding="utf-8") as fh:
            pairs = {tuple(l.strip().split("\t")) for i, l in enumerate(fh) if i > 0 and l.strip()}
        self.assertIn(("g1_1", "K00001"), pairs)
        self.assertIn(("g2_1", "K00001"), pairs)
        self.assertIn(("g2_1", "K00002"), pairs)
        self.assertNotIn(("zero_ko_1", "K00001"), pairs)

        # Check CHECKM2 still received ALL 3 unclustered per-genome FAA files
        cm_report = (outdir / "build/checkm2/quality_report.tsv").read_text(encoding="utf-8").splitlines()
        self.assertEqual(cm_report, ["g1.faa", "g2.faa", "zero_ko.faa"])

        # Edit eggnog DB version -> -resume MUST invalidate VERIFY_EGGNOG_DB and EGGNOG_MAPPER
        _create_synthetic_eggnog_db(eggnog_db, version="5.0.3", mode="diamond")
        self._run_nf(
            "-resume",
            "--mode", "build",
            "--genomes_dir", str(gdir),
            "--annotation_backend", "eggnog",
            "--eggnog_db", str(eggnog_db),
            "--cluster_proteins", "true",
            "--protein_clustering_mode", "exact",
            "--annotation_chunk_size", "2",
            "--checkm2_db", str(checkm2_db.parent),
            "--outdir", str(outdir),
            "-with-trace", "run2.tsv",
        )
        cfg2 = json.loads((outdir / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertEqual(cfg2["annotation_provenance"]["db_version"], "5.0.3")
        trace2 = (self.root / "run2.tsv").read_text(encoding="utf-8")
        self.assertRegex(trace2, r"VERIFY_EGGNOG_DB.*COMPLETED")
        self.assertRegex(trace2, r"EGGNOG_MAPPER.*COMPLETED")

    def test_verify_kofam_db_is_strictly_read_only_for_explicit_kofam_db(self):
        self._install_mock_build_tools()
        gdir = self.root / "genomes_ro"
        gdir.mkdir()
        (gdir / "g1.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")

        ro_db = self.root / "readonly_kofam"
        ro_db.mkdir()
        (ro_db / ".stub").touch()
        ro_db.chmod(stat.S_IRUSR | stat.S_IXUSR)
        self.addCleanup(lambda: ro_db.chmod(stat.S_IRWXU))

        # Explicit read-only stub dir MUST succeed without trying to mkdir/touch inside it
        outdir = self.root / "res_ro"
        self._run_nf(
            "--mode", "build",
            "--genomes_dir", str(gdir),
            "--kofam_db", str(ro_db),
            "--skip_checkm2", "true",
            "--record_annotation_provenance", "false",
            "--outdir", str(outdir),
        )
        self.assertFalse((ro_db / "ko_list").exists())
        self.assertFalse((outdir / "build/tethys/preprocess/annotation_metadata.json").exists())
        cfg = json.loads((outdir / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertNotIn("annotation_backend", cfg)

        # Explicit non-stub invalid dir MUST fail without writing or downloading
        bad_db = self.root / "invalid_kofam"
        bad_db.mkdir()
        bad_db.chmod(stat.S_IRUSR | stat.S_IXUSR)
        self.addCleanup(lambda: bad_db.chmod(stat.S_IRWXU))
        self._run_nf(
            "--mode", "build",
            "--genomes_dir", str(gdir),
            "--kofam_db", str(bad_db),
            "--skip_checkm2", "true",
            "--outdir", str(self.root / "res_bad_ro"),
            expected_error="read-only",
        )

        # Also test relative --kofam_db path (resolved from launch dir) + default local provenance recording
        outdir_prov = self.root / "res_ro_prov"
        self._run_nf(
            "--mode", "build",
            "--genomes_dir", str(gdir),
            "--kofam_db", "./readonly_kofam",
            "--skip_checkm2", "true",
            "--outdir", str(outdir_prov),
        )
        cfg_prov = json.loads((outdir_prov / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertEqual(cfg_prov["annotation_backend"], "kofamscan")
        self.assertEqual(cfg_prov["annotation_provenance"]["db_version"], "stub")

        # Same-size, same-mtime nested HMM byte edit under --full_db_checksum true MUST invalidate
        # VERIFY_KOFAM_DB AND KOFAM_SCAN (not just RECORD_KOFAM_META)!
        kofam_edit = self.root / "kofam_resume_edit"
        (kofam_edit / "profiles").mkdir(parents=True)
        (kofam_edit / ".stub").touch()
        hmm_file = kofam_edit / "profiles" / "K00001.hmm"
        hmm_file.write_bytes(b"HMMER3/f [3.3.2]\nAAAA\n")
        orig_stat = hmm_file.stat()
        out_kres = self.root / "res_kofam_resume"
        kres_args = (
            "--mode", "build",
            "--genomes_dir", str(gdir),
            "--kofam_db", str(kofam_edit),
            "--full_db_checksum", "true",
            "--skip_checkm2", "true",
            "--outdir", str(out_kres),
        )
        self._run_nf(*kres_args, "-with-trace", "kres1.tsv")
        hmm_file.write_bytes(b"HMMER3/f [3.3.2]\nBBBB\n")
        os.utime(hmm_file, ns=(orig_stat.st_atime_ns, orig_stat.st_mtime_ns))
        self._run_nf("-resume", *kres_args, "-with-trace", "kres2.tsv")
        kres2 = (self.root / "kres2.tsv").read_text(encoding="utf-8")
        self.assertRegex(kres2, r"VERIFY_KOFAM_DB.*COMPLETED")
        self.assertRegex(kres2, r"KOFAM_SCAN.*COMPLETED")
        self.assertRegex(kres2, r"RECORD_KOFAM_META.*COMPLETED")

        # Explicit non-stub KOfam DB with 0-byte ko_list must fail read-only verification
        empty_ko_db = self.root / "empty_ko_kofam"
        (empty_ko_db / "profiles").mkdir(parents=True)
        (empty_ko_db / "ko_list").write_text("", encoding="utf-8")
        self._run_nf(
            "--mode", "build",
            "--genomes_dir", str(gdir),
            "--kofam_db", str(empty_ko_db),
            "--skip_checkm2", "true",
            "--outdir", str(self.root / "res_empty_ko"),
            expected_error="non-empty ko_list",
        )

    def test_awsbatch_preflight_rejects_v11_flags_before_submission(self):
        # Override executor to local so Nextflow enters main.nf offline without fetching nf-amazon
        aws_local_cfg = self.root / "aws_preflight_offline.config"
        aws_local_cfg.write_text("profiles { awsbatch { process.executor = 'local' } }\n", encoding="utf-8")
        for flag_args in [
            ("--annotation_backend", "eggnog"),
            ("--cluster_proteins", "true"),
            ("--eggnog_mode", "mmseqs"),
            ("--mmseqs_min_seq_id", "0.85"),
            ("--full_db_checksum", "true"),
            ("--prefilter_min_ani", "96.0"),
            ("--prefilter_min_kmers", "100"),
            ("--prefilter_min_count_correct", "5"),
            ("--prefilter_min_abundance", "1.0"),
            ("--prefilter_min_samples", "2"),
            ("--prefilter_max_species", "10"),
            ("--prefilter_sylph_options=--no-ci",),
            ("--gtdb_max_strains_per_species", "3"),
            ("--gtdb_min_completeness", "95.0"),
            ("--gtdb_max_contamination", "2.0"),
            ("--gtdb_fail_on_missing", "false"),
        ]:
            env = {
                **os.environ,
                "NXF_OFFLINE": "true",
                "NXF_DISABLE_CHECK_LATEST": "true",
                "NXF_PLUGINS_DEFAULT": "false",
                "TETHYS_AWS_QUEUE": "dummy-q",
                "TETHYS_AWS_JOB_ROLE": "arn:aws:iam::123456789012:role/dummy",
                "TETHYS_AWS_BUILD_IMAGE": "123456789012.dkr.ecr.us-west-2.amazonaws.com/build@sha256:" + "a" * 64,
                "TETHYS_AWS_TETHYS_IMAGE": "123456789012.dkr.ecr.us-west-2.amazonaws.com/tethys@sha256:" + "b" * 64,
            }
            res = subprocess.run(
                [
                    "nextflow", "run", "main.nf",
                    "-c", str(aws_local_cfg),
                    "-profile", "awsbatch",
                    "-ansi-log", "false",
                    "--mode", "build",
                    "--skip_checkm2", "true",
                    *flag_args,
                ],
                cwd=self.root,
                env=env,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=60,
            )
            self.assertNotEqual(res.returncode, 0, res.stdout)
            self.assertIn("not supported on awsbatch", res.stdout.lower(), f"args={flag_args}: {res.stdout}")


if __name__ == "__main__":
    unittest.main()
