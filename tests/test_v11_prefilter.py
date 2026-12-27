import csv
import gzip
import hashlib
import http.server
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import unittest
import zipfile
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]
COLLECT_SCRIPT = REPO / "bin" / "tethys-collect-gtdb-hits.py"
FETCH_SCRIPT = REPO / "bin" / "tethys-fetch-gtdb-genomes.py"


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


def _write_gz(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(text.encode("utf-8"), mtime=0))


def _write_synthetic_gtdb_metadata(path: Path) -> None:
    rows = [
        "accession\tgtdb_taxonomy\tgtdb_genome_representative\tcheckm_completeness\tcheckm_contamination\tcontig_count",
        "RS_GCF_020181455.1\td__Bacteria;s__Bacteroides_A\tRS_GCF_020181455.1\t99.1\t0.5\t10",
        "RS_GCF_020181455.2\td__Bacteria;s__Bacteroides_A\tRS_GCF_020181455.1\t98.5\t0.8\t12",
        "GB_GCA_000000101.1\td__Bacteria;s__Bacteroides_A\tRS_GCF_020181455.1\t97.0\t1.0\t20",
        "GB_GCA_000000102.1\td__Bacteria;s__Bacteroides_A\tRS_GCF_020181455.1\t85.0\t1.0\t5",  # fails min_completeness=90
        "GB_GCA_000000103.1\td__Bacteria;s__Bacteroides_A\tRS_GCF_020181455.1\t99.0\t8.0\t5",  # fails max_contamination=5
        "GB_GCA_000000104.1\td__Bacteria;s__Bacteroides_A\tRS_GCF_020181455.1\tNA\t0.5\t5",    # missing quality excluded
        "RS_GCF_020353915.1\td__Bacteria;s__Escherichia_A\tRS_GCF_020353915.1\t99.5\t0.2\t2",
        "RS_GCF_099999999.1\td__Bacteria;s__Decoy_A\tRS_GCF_099999999.1\t99.0\t0.1\t1",
    ]
    _write_gz(path, "\n".join(rows) + "\n")


class CollectGtdbHitsCliTests(unittest.TestCase):
    def _run_collect(self, *args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, str(COLLECT_SCRIPT), *args],
            env={**os.environ, "PYTHONPATH": str(REPO)},
            capture_output=True,
            text=True,
        )

    def test_cohort_union_representative_collapse_conspecific_expansion_and_dedup(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            screens = tmp / "screens"
            screens.mkdir()
            # Sample 1: detects strain GB_GCA_000000101.1 (maps to rep GCF_020181455.1) + GCF_020353915.1
            (screens / "mock A.sylph.tsv").write_text(
                "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\tEff_cov\n"
                "reads_1.fastq.gz\t/db/GB_GCA_000000101.1_genomic.fna.gz\t40.0\t42.0\t98.5\t12.0\n"
                "reads_1.fastq.gz\t/db/RS_GCF_020353915.1_genomic.fna.gz\t60.0\t58.0\t99.2\t18.0\n",
                encoding="utf-8",
            )
            # Sample 2: header-only negative sample (valid)
            (screens / "mock-B.sylph.tsv").write_text(
                "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\tEff_cov\n",
                encoding="utf-8",
            )
            # Sample 3: detects GCF_020181455.1 directly + sub-threshold decoy (ANI 91.0 < 95.0)
            (screens / "mock.C.sylph.tsv").write_text(
                "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\tEff_cov\n"
                "reads_1.fastq.gz\t/db/RS_GCF_020181455.1_genomic.fna.gz\t50.0\t50.0\t99.0\t15.0\n"
                "reads_1.fastq.gz\t/db/RS_GCF_099999999.1_genomic.fna.gz\t1.0\t1.0\t91.0\t1.0\n",
                encoding="utf-8",
            )

            meta = tmp / "bac120_metadata.tsv.gz"
            _write_synthetic_gtdb_metadata(meta)

            # Local genome list containing GCF_020181455.1 (should deduplicate under prefer_local, NOT GCF_020181455.2!)
            local_ids = tmp / "local_ids.list"
            local_ids.write_text("GCF_020181455.1\n", encoding="utf-8")

            out_dir = tmp / "out"
            proc = self._run_collect(
                "--screens_dir", str(screens),
                "--gtdb_metadata", str(meta),
                "--strain_mode", "conspecific",
                "--max_strains_per_species", "2",
                "--min_ani", "95.0",
                "--min_samples", "1",
                "--local_genome_ids", str(local_ids),
                "--dedup_policy", "prefer_local",
                "-o", str(out_dir),
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)

            # Summary should count 2 distinct samples for GCF_020181455.1 (collapsed from mock A strain + mock.C rep)
            with (out_dir / "cohort_screen_summary.tsv").open(newline="", encoding="utf-8") as fh:
                summary = {r["ncbi_accession"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(set(summary.keys()), {"GCF_020181455.1", "GCF_020353915.1"})
            self.assertEqual(int(summary["GCF_020181455.1"]["n_samples_detected"]), 2)
            self.assertEqual(int(summary["GCF_020353915.1"]["n_samples_detected"]), 1)

            # Selected: GCF_020181455.1 deduplicated (prefer_local); its top conspecific strain GCF_020181455.2 kept;
            # GCF_020353915.1 kept; GCA_000000102/103/104 excluded by QC/cap; decoy excluded by ANI.
            with (out_dir / "selected_accessions.tsv").open(newline="", encoding="utf-8") as fh:
                selected = [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]
            self.assertEqual(selected, ["GCF_020181455.2", "GCF_020353915.1"])

            with (out_dir / "deduplicated_accessions.tsv").open(newline="", encoding="utf-8") as fh:
                dedup = [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]
            self.assertEqual(dedup, ["GCF_020181455.1"])

            # Strict dedup_policy=error must fail fast on local overlap
            proc_err = self._run_collect(
                "--screens_dir", str(screens),
                "--gtdb_metadata", str(meta),
                "--local_genome_ids", str(local_ids),
                "--dedup_policy", "error",
                "-o", str(tmp / "out_err"),
            )
            self.assertNotEqual(proc_err.returncode, 0)
            self.assertIn("GCF_020181455.1", proc_err.stderr)

    def test_rejects_nonfinite_abundance_and_zero_hit_without_fallback(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            bad = tmp / "bad_screens"
            bad.mkdir()
            (bad / "s1.sylph.tsv").write_text(
                "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\n"
                "reads_1.fastq.gz\tRS_GCF_020181455.1.fna\tNaN\t1.0\t99.0\n",
                encoding="utf-8",
            )
            p_nan = self._run_collect("--screens_dir", str(bad), "-o", str(tmp / "o1"))
            self.assertNotEqual(p_nan.returncode, 0)

            empty = tmp / "empty_screens"
            empty.mkdir()
            (empty / "s1.sylph.tsv").write_text(
                "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\n",
                encoding="utf-8",
            )
            p_zero = self._run_collect("--screens_dir", str(empty), "-o", str(tmp / "o2"))
            self.assertNotEqual(p_zero.returncode, 0)

            # With --allow_empty (when local/MGnify fallback exists), 0 hits succeeds cleanly
            p_ok = self._run_collect("--screens_dir", str(empty), "--allow_empty", "-o", str(tmp / "o3"))
            self.assertEqual(p_ok.returncode, 0, p_ok.stderr)

    def test_pre_threshold_rep_collapse_incomplete_metadata_and_row_validation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            meta = tmp / "bac120_metadata.tsv.gz"
            _write_gz(
                meta,
                "accession\tgtdb_taxonomy\tgtdb_genome_representative\tcheckm_completeness\tcheckm_contamination\tcontig_count\n"
                "RS_GCF_020181455.1\td__Bacteria;s__Bact_A\tRS_GCF_020181455.1\t99.0\t0.5\t10\n"
                "GB_GCA_000000101.1\td__Bacteria;s__Bact_A\tRS_GCF_020181455.1\t98.0\t0.5\t12\n",
            )
            # Two conspecific strains at 0.6% + 0.6% = 1.2% within same sample MUST pass --min_abundance 1.0
            screens = tmp / "screens_collapse"
            screens.mkdir()
            (screens / "s1.sylph.tsv").write_text(
                "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\n"
                "r1\tRS_GCF_020181455.1.fna\t0.6\t0.6\t98.0\n"
                "r1\tGB_GCA_000000101.1.fna\t0.6\t0.6\t97.5\n",
                encoding="utf-8",
            )
            out_col = tmp / "out_col"
            p_col = self._run_collect(
                "--screens_dir", str(screens),
                "--gtdb_metadata", str(meta),
                "--min_abundance", "1.0",
                "-o", str(out_col),
            )
            self.assertEqual(p_col.returncode, 0, p_col.stderr)
            with (out_col / "selected_accessions.tsv").open(newline="", encoding="utf-8") as fh:
                self.assertEqual([r["accession"] for r in csv.DictReader(fh, delimiter="\t")], ["GCF_020181455.1"])

            # Incomplete metadata (screened accession absent from metadata) -> must fail fast
            screens_unk = tmp / "screens_unk"
            screens_unk.mkdir()
            (screens_unk / "s1.sylph.tsv").write_text(
                "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\n"
                "r1\tRS_GCF_777777777.1.fna\t5.0\t5.0\t99.0\n",
                encoding="utf-8",
            )
            p_unk = self._run_collect(
                "--screens_dir", str(screens_unk),
                "--gtdb_metadata", str(meta),
                "-o", str(tmp / "out_unk"),
            )
            self.assertNotEqual(p_unk.returncode, 0)
            self.assertIn("missing from --gtdb_metadata", p_unk.stderr)

            # Blank Genome_file and out-of-range ANI > 100 -> must fail fast
            for bad_row in [
                "r1\t\t5.0\t5.0\t99.0\n",
                "r1\tRS_GCF_020181455.1.fna\t5.0\t5.0\t105.0\n",
            ]:
                sbad = tmp / f"bad_{abs(hash(bad_row))}"
                sbad.mkdir()
                (sbad / "s1.sylph.tsv").write_text(
                    "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\n" + bad_row,
                    encoding="utf-8",
                )
                self.assertNotEqual(self._run_collect("--screens_dir", str(sbad), "-o", str(tmp / f"o_{abs(hash(bad_row))}")).returncode, 0)

            # Ambiguous local crosswalk (including .1.left / .1.right suffixes) -> must fail
            amb_local = tmp / "amb_local.list"
            amb_local.write_text("GCF_020181455.1.left\nGCF_020181455.1.right\n", encoding="utf-8")
            p_amb = self._run_collect(
                "--screens_dir", str(screens),
                "--gtdb_metadata", str(meta),
                "--local_genome_ids", str(amb_local),
                "-o", str(tmp / "out_amb"),
            )
            self.assertNotEqual(p_amb.returncode, 0)
            self.assertIn("Ambiguous local crosswalk", p_amb.stderr)

            # Single owner with ID + original assembly alias -> must succeed cleanly
            ok_local = tmp / "ok_local.list"
            ok_local.write_text("MGYG1\tGCF_020181455.1_genomic.fna.gz\n", encoding="utf-8")
            p_ok_alias = self._run_collect(
                "--screens_dir", str(screens),
                "--gtdb_metadata", str(meta),
                "--local_genome_ids", str(ok_local),
                "--allow_empty",
                "-o", str(tmp / "out_ok_alias"),
            )
            self.assertEqual(p_ok_alias.returncode, 0, p_ok_alias.stderr)

            # Chained representative (A -> B -> C) and missing rep target -> must fail
            chain_meta = tmp / "chain_meta.tsv.gz"
            _write_gz(
                chain_meta,
                "accession\tgtdb_taxonomy\tgtdb_genome_representative\tcheckm_completeness\tcheckm_contamination\tcontig_count\n"
                "RS_GCF_020181455.1\td__Bacteria;s__A\tGB_GCA_000000101.1\t99.0\t0.5\t10\n"
                "GB_GCA_000000101.1\td__Bacteria;s__A\tRS_GCF_020353915.1\t98.0\t0.5\t10\n"
                "RS_GCF_020353915.1\td__Bacteria;s__A\tRS_GCF_020353915.1\t99.0\t0.5\t10\n",
            )
            p_chain = self._run_collect("--screens_dir", str(screens), "--gtdb_metadata", str(chain_meta), "-o", str(tmp / "o_chain"))
            self.assertNotEqual(p_chain.returncode, 0)
            self.assertIn("Non-canonical GTDB representative chain", p_chain.stderr)


class FetchGtdbGenomesCliTests(unittest.TestCase):
    def _run_fetch(self, *args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, str(FETCH_SCRIPT), *args],
            env={**os.environ, "PYTHONPATH": str(REPO)},
            capture_output=True,
            text=True,
        )

    def test_local_only_resolves_flat_and_sharded_and_enforces_fail_on_missing(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            mirror = tmp / "mirror"
            # Flat gzipped + NCBI sharded layout
            _write_gz(mirror / "GCF_020181455.1_genomic.fna.gz", ">c1\nATGAAACCC\n")
            sharded = mirror / "GCF" / "020" / "353" / "915" / "GCF_020353915.1.fna"
            sharded.parent.mkdir(parents=True)
            sharded.write_text(">c2\nATGGGGTTT\n", encoding="utf-8")

            sel = tmp / "selected.tsv"
            sel.write_text(
                "accession\tgtdb_species\tis_representative\n"
                "GCF_020181455.1\ts__A\ttrue\n"
                "GCF_020353915.1\ts__B\ttrue\n",
                encoding="utf-8",
            )
            out = tmp / "fetched"
            proc = self._run_fetch(
                "--selected_accessions", str(sel),
                "--fetch_source", "local_only",
                "--gtdb_genomes_dir", str(mirror),
                "-o", str(out),
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                sorted(p.name for p in (out / "genomes").iterdir()),
                ["GCF_020181455.1.fna", "GCF_020353915.1.fna"],
            )
            meta = json.loads((out / "prefilter_metadata.json").read_text(encoding="utf-8"))
            self.assertEqual(meta["selected"], 2)
            self.assertEqual(meta["fetched"], 2)
            self.assertEqual(meta["missing"], 0)

            # Missing accession fails under strict --fail_on_missing (default)
            sel_missing = tmp / "selected_missing.tsv"
            sel_missing.write_text(
                "accession\tgtdb_species\tis_representative\n"
                "GCF_020181455.1\ts__A\ttrue\n"
                "GCF_999999999.1\ts__Missing\ttrue\n",
                encoding="utf-8",
            )
            p_fail = self._run_fetch(
                "--selected_accessions", str(sel_missing),
                "--fetch_source", "local_only",
                "--gtdb_genomes_dir", str(mirror),
                "-o", str(tmp / "out_fail"),
            )
            self.assertNotEqual(p_fail.returncode, 0)

            # With --no_fail_on_missing, logs missing_accessions.tsv and succeeds with remaining genome
            out_partial = tmp / "out_partial"
            p_part = self._run_fetch(
                "--selected_accessions", str(sel_missing),
                "--fetch_source", "local_only",
                "--gtdb_genomes_dir", str(mirror),
                "--no_fail_on_missing",
                "-o", str(out_partial),
            )
            self.assertEqual(p_part.returncode, 0, p_part.stderr)
            meta_p = json.loads((out_partial / "prefilter_metadata.json").read_text(encoding="utf-8"))
            self.assertEqual(meta_p["fetched"], 1)
            self.assertEqual(meta_p["missing"], 1)
            self.assertIn("GCF_999999999.1", (out_partial / "missing_accessions.tsv").read_text(encoding="utf-8"))

    def test_loopback_http_mirror_fetches_gz_and_zip_verifies_sha256_and_populates_cache(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            serve_dir = tmp / "http_root"
            serve_dir.mkdir()
            fasta_1 = b">c1\nATGAAACCCGGG\n"
            gz_bytes_1 = gzip.compress(fasta_1)
            (serve_dir / "GCF_020181455.1.fna.gz").write_bytes(gz_bytes_1)

            # Zip package (like NCBI Datasets v2) for accession 2
            fasta_2 = b">c2\nATGGGGTTTTAA\n"
            zip_buf = io.BytesIO()
            with zipfile.ZipFile(zip_buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
                zf.writestr("ncbi_dataset/data/GCF_020353915.1/GCF_020353915.1_genomic.fna", fasta_2)
            (serve_dir / "GCF_020353915.1.zip").write_bytes(zip_buf.getvalue())

            checksums = tmp / "checksums.tsv"
            checksums.write_text(
                f"GCF_020181455.1\t{hashlib.sha256(fasta_1).hexdigest()}\n"
                f"GCF_020353915.1\t{hashlib.sha256(fasta_2).hexdigest()}\n",
                encoding="utf-8",
            )

            class QuietHandler(http.server.SimpleHTTPRequestHandler):
                def __init__(self, *a, **kw):
                    super().__init__(*a, directory=str(serve_dir), **kw)

                def log_message(self, format, *args):
                    pass

            server = http.server.HTTPServer(("127.0.0.1", 0), QuietHandler)
            port = server.server_address[1]
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            self.addCleanup(server.shutdown)
            self.addCleanup(server.server_close)

            sel = tmp / "selected.tsv"
            sel.write_text(
                "accession\tgtdb_species\tis_representative\n"
                "GCF_020181455.1\ts__A\ttrue\n"
                "GCF_020353915.1\ts__B\ttrue\n",
                encoding="utf-8",
            )
            cache = tmp / "cache"
            out1 = tmp / "out1"
            p1 = self._run_fetch(
                "--selected_accessions", str(sel),
                "--fetch_source", "local_then_mirror",
                "--mirror_url", f"http://127.0.0.1:{port}",
                "--cache_dir", str(cache),
                "--checksum_manifest", str(checksums),
                "-o", str(out1),
            )
            self.assertEqual(p1.returncode, 0, p1.stderr)
            self.assertEqual((out1 / "genomes" / "GCF_020181455.1.fna").read_bytes(), fasta_1)
            self.assertEqual((out1 / "genomes" / "GCF_020353915.1.fna").read_bytes(), fasta_2)
            meta1 = json.loads((out1 / "prefilter_metadata.json").read_text(encoding="utf-8"))
            self.assertEqual(meta1["fetched"], 2)
            self.assertEqual(meta1["reused_cache"], 0)

            # Second run with local_only against populated cache reuses both without HTTP
            out2 = tmp / "out2"
            p2 = self._run_fetch(
                "--selected_accessions", str(sel),
                "--fetch_source", "local_only",
                "--cache_dir", str(cache),
                "--checksum_manifest", str(checksums),
                "-o", str(out2),
            )
            self.assertEqual(p2.returncode, 0, p2.stderr)
            meta2 = json.loads((out2 / "prefilter_metadata.json").read_text(encoding="utf-8"))
            self.assertEqual(meta2["reused_cache"], 2)
            self.assertEqual(meta2["fetched"], 2)

            # Corrupt checksum (with complete manifest coverage) must fail fast even under --no_fail_on_missing
            sha1 = hashlib.sha256(fasta_1).hexdigest()
            sha2 = hashlib.sha256(fasta_2).hexdigest()
            bad_cs = tmp / "bad_cs.tsv"
            bad_cs.write_text(
                f"GCF_020181455.1\t{'0' * 64}\nGCF_020353915.1\t{sha2}\n",
                encoding="utf-8",
            )
            p_bad = self._run_fetch(
                "--selected_accessions", str(sel),
                "--fetch_source", "local_only",
                "--cache_dir", str(cache),
                "--checksum_manifest", str(bad_cs),
                "--no_fail_on_missing",
                "-o", str(tmp / "out_bad"),
            )
            self.assertNotEqual(p_bad.returncode, 0)
            self.assertIn("SHA-256 mismatch", p_bad.stderr)

            # Partial checksum manifest missing a selected accession must also fail fast
            partial_cs = tmp / "partial_cs.tsv"
            partial_cs.write_text(f"GCF_020181455.1\t{sha1}\n", encoding="utf-8")
            p_partial = self._run_fetch(
                "--selected_accessions", str(sel),
                "--fetch_source", "local_only",
                "--cache_dir", str(cache),
                "--checksum_manifest", str(partial_cs),
                "-o", str(tmp / "out_partial_cs"),
            )
            self.assertNotEqual(p_partial.returncode, 0)
            self.assertIn("missing entries", p_partial.stderr)

    def test_rejects_version_prefix_collision_unrelated_zip_and_protein_fasta(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            # Mirror has ONLY GCF_020181455.10 or GCF_020181455.1junk (must NOT satisfy GCF_020181455.1!)
            mirror = tmp / "mirror"
            _write_gz(mirror / "GCF_020181455.10_genomic.fna.gz", ">c1\nATGAAACCC\n")
            _write_gz(mirror / "GCF_020181455.1junk.fna.gz", ">c1\nATGAAACCC\n")
            sel = tmp / "sel.tsv"
            sel.write_text("accession\tgtdb_species\tis_representative\nGCF_020181455.1\ts__A\ttrue\n", encoding="utf-8")
            p_ver = self._run_fetch(
                "--selected_accessions", str(sel),
                "--fetch_source", "local_only",
                "--gtdb_genomes_dir", str(mirror),
                "-o", str(tmp / "o_ver"),
            )
            self.assertNotEqual(p_ver.returncode, 0)

            # FASTA header carrying a conflicting foreign assembly accession must fail
            hdr_mirror = tmp / "hdr_mirror"
            hdr_mirror.mkdir()
            (hdr_mirror / "GCF_020181455.1.fna").write_text(">GCA_000000101.1 contig1\nATGAAACCC\n", encoding="utf-8")
            p_hdr = self._run_fetch(
                "--selected_accessions", str(sel),
                "--fetch_source", "local_only",
                "--gtdb_genomes_dir", str(hdr_mirror),
                "--no_fail_on_missing",
                "-o", str(tmp / "o_hdr"),
            )
            self.assertNotEqual(p_hdr.returncode, 0)
            self.assertIn("conflicting assembly accession", p_hdr.stderr)

            # Protein FASTA disguised as .fna must fail integrity check even with --no_fail_on_missing
            prot_mirror = tmp / "prot_mirror"
            prot_mirror.mkdir()
            (prot_mirror / "GCF_020181455.1.fna").write_text(">p1\nMKTLLVFPQE*\n", encoding="utf-8")
            p_prot = self._run_fetch(
                "--selected_accessions", str(sel),
                "--fetch_source", "local_only",
                "--gtdb_genomes_dir", str(prot_mirror),
                "--no_fail_on_missing",
                "-o", str(tmp / "o_prot"),
            )
            self.assertNotEqual(p_prot.returncode, 0)
            self.assertIn("Non-IUPAC nucleotide", p_prot.stderr)

            # ZIP containing matching basename under a foreign accession directory MUST fail (contradictory identity)
            zbuf = io.BytesIO()
            with zipfile.ZipFile(zbuf, "w") as zf:
                zf.writestr("ncbi_dataset/data/GCA_000000101.1/GCF_020181455.1_genomic.fna", ">c1\nATGAAA\n")
            bad_zip = zbuf.getvalue()

            class BadZipHandler(http.server.BaseHTTPRequestHandler):
                def do_GET(self):
                    if self.path == "/GCF_020181455.1.zip":
                        self.send_response(200)
                        self.end_headers()
                        self.wfile.write(bad_zip)
                    else:
                        self.send_response(404)
                        self.end_headers()
                def log_message(self, fmt, *args):
                    pass

            srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), BadZipHandler)
            t = threading.Thread(target=srv.serve_forever, daemon=True)
            t.start()
            try:
                p_zip = self._run_fetch(
                    "--selected_accessions", str(sel),
                    "--fetch_source", "local_then_mirror",
                    "--mirror_url", f"http://127.0.0.1:{srv.server_address[1]}",
                    "--no_fail_on_missing",
                    "-o", str(tmp / "o_zip"),
                )
            finally:
                srv.shutdown()
                srv.server_close()
            self.assertNotEqual(p_zip.returncode, 0)
            self.assertIn("contradictory accessions", p_zip.stderr)


class PrefilterWorkflowTests(unittest.TestCase):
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
        self.local_cfg.write_text("process.cpus = 1\nprocess.memory = '1 GB'\nprocess.resourceLimits = [ cpus: 1, memory: 2.GB ]\n", encoding="utf-8")
        self._install_mock_tools()

    def _install_mock_tools(self):
        scripts = self.root / "bin"
        (scripts / "sylph").write_text(
            f"#!{sys.executable}\n"
            "import sys\n"
            "cmd = sys.argv[1]\n"
            "if cmd == 'inspect':\n"
            "    import os\n"
            "    k = os.environ.get('TETHYS_MOCK_SYLPH_K', '31')\n"
            "    c = os.environ.get('TETHYS_MOCK_SYLPH_C', '200')\n"
            "    print(f'- c: {c}\\n  k: {k}\\n  min_spacing_parameter: 30\\n  num_genomes: 3')\n"
            "elif cmd == 'profile':\n"
            "    import os\n"
            "    exp_k = os.environ.get('TETHYS_MOCK_SYLPH_K', '31')\n"
            "    exp_c = os.environ.get('TETHYS_MOCK_SYLPH_C', '200')\n"
            "    assert '-k' in sys.argv and sys.argv[sys.argv.index('-k') + 1] == exp_k, sys.argv\n"
            "    assert '-c' in sys.argv and int(sys.argv[sys.argv.index('-c') + 1]) <= int(exp_c), sys.argv\n"
            "    print('Sample_file\\tGenome_file\\tTaxonomic_abundance\\tSequence_abundance\\tAdjusted_ANI\\tEff_cov')\n"
            "    if os.environ.get('TETHYS_MOCK_ZERO_HITS') != '1':\n"
            "        print('reads_1.fastq.gz\\t/gtdb/RS_GCF_020181455.1_genomic.fna.gz\\t60.0\\t60.0\\t99.5\\t20.0')\n"
            "        print('reads_1.fastq.gz\\t/gtdb/RS_GCF_020353915.1_genomic.fna.gz\\t40.0\\t40.0\\t98.8\\t12.0')\n",
            encoding="utf-8",
        )
        (scripts / "sylph").chmod(0o755)

        (scripts / "pyrodigal").write_text(
            f"#!{sys.executable}\n"
            "import sys\nfrom pathlib import Path\n"
            "inp = Path(sys.argv[sys.argv.index('-i') + 1])\n"
            "faa = Path(sys.argv[sys.argv.index('-a') + 1])\n"
            "ffn = Path(sys.argv[sys.argv.index('-d') + 1])\n"
            "gid = inp.stem\n"
            "faa.write_text(f'>{gid}_1\\nMKTLLV*\\n')\n"
            "ffn.write_text(f'>{gid}_1\\nATGAAAACC\\n')\n"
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

        (scripts / "tethys-preprocess.py").write_text(
            f"#!{sys.executable}\n"
            "import argparse, csv, gzip, shutil\nfrom pathlib import Path\n"
            "p = argparse.ArgumentParser()\n"
            "p.add_argument('-i', '--input', required=True)\n"
            "p.add_argument('-a', '--annotations', required=True)\n"
            "p.add_argument('-o', '--output_directory', required=True)\n"
            "p.add_argument('-f', '--annotation_format', default='custom')\n"
            "p.add_argument('--annotation_metadata', default=None)\n"
            "p.add_argument('--strict_annotations', action='store_true')\n"
            "p.add_argument('--index_all_cds', action='store_true')\n"
            "args = p.parse_args()\n"
            "out = Path(args.output_directory); out.mkdir(parents=True, exist_ok=True)\n"
            "with open(args.input) as fh, gzip.open(out / 'genomes.tsv.gz', 'wt') as gf, gzip.open(out / 'feature_mapping.tsv.gz', 'wt') as fm:\n"
            "    for row in csv.reader(fh, delimiter='\\t'):\n"
            "        gf.write(f'{row[0]}\\t{row[1]}\\n')\n"
            "        fm.write(f'{row[0]}_1\\t[\"K00001\"]\\t{row[0]}\\n')\n"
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

        profile_shim = (
            f"#!{sys.executable}\n"
            "import argparse\nfrom pathlib import Path\n"
            "p = argparse.ArgumentParser()\n"
            "p.add_argument('-1', dest='r1'); p.add_argument('-2', dest='r2')\n"
            "p.add_argument('-n'); p.add_argument('-d'); p.add_argument('-o')\n"
            "args, _ = p.parse_known_args()\n"
            "out = Path(args.o) / args.n / 'output'\n"
            "out.mkdir(parents=True, exist_ok=True)\n"
            "(out / 'table.tsv').write_text('ok\\n')\n"
        )
        (scripts / "tethys-profile-taxonomy.py").write_text(profile_shim, encoding="utf-8")
        (scripts / "tethys-profile-pathway.py").write_text(profile_shim, encoding="utf-8")
        (scripts / "tethys-merge.py").write_text(
            f"#!{sys.executable}\n"
            "import argparse\nfrom pathlib import Path\n"
            "p = argparse.ArgumentParser()\n"
            "p.add_argument('--output_directory', required=True)\n"
            "args, _ = p.parse_known_args()\n"
            "out = Path(args.output_directory); out.mkdir(parents=True, exist_ok=True)\n"
            "(out / 'merged.nc').write_text('ok\\n')\n",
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

    def test_three_sample_all_mode_screens_fetches_builds_profiles_and_resumes_cleanly(self):
        reads_dir = self.root / "reads"
        reads_dir.mkdir()
        (reads_dir / "r1.fq.gz").write_bytes(b"\x1f\x8b")
        (reads_dir / "r2.fq.gz").write_bytes(b"\x1f\x8b")
        sheet = self.root / "samplesheet.csv"
        sheet.write_text(
            "sample_id,fastq_1,fastq_2\n"
            "mock A,reads/r1.fq.gz,reads/r2.fq.gz\n"
            "mock-B,reads/r1.fq.gz,reads/r2.fq.gz\n"
            "mock.C,reads/r1.fq.gz,reads/r2.fq.gz\n",
            encoding="utf-8",
        )
        syldb = self.root / "gtdb.syldb"
        syldb.write_bytes(b"SYLDB_DUMMY")
        mirror = self.root / "gtdb_mirror"
        mirror.mkdir()
        _write_gz(mirror / "GCF_020181455.1.fna.gz", ">c1\nATGAAA\n")
        _write_gz(mirror / "GCF_020353915.1.fna.gz", ">c2\nATGCCC\n")
        _write_gz(mirror / "GCF_099999999.1.fna.gz", ">decoy\nATGTTT\n")
        # Add 63 extra decoys (66 total > 64 fast threshold) to prove --full_db_checksum catches same-size same-mtime edits!
        for i in range(63):
            _write_gz(mirror / f"GCF_0800000{i:02d}.1.fna.gz", f">d{i}\nATGAAA\n")
        kofam = self.root / "kofam_stub"
        kofam.mkdir()
        (kofam / ".stub").touch()

        outdir = self.root / "res_all"
        args = (
            "--mode", "all",
            "--samplesheet", str(sheet),
            "--gtdb_syldb", str(syldb),
            "--gtdb_genomes_dir", str(mirror),
            "--gtdb_fetch_source", "local_only",
            "--prefilter_sylph_options=--no-ci",
            "--full_db_checksum", "true",
            "--kofam_db", str(kofam),
            "--skip_checkm2", "true",
            "--outdir", str(outdir),
        )
        self._run_nf(*args, "-with-trace", "all1.tsv")

        with (self.root / "all1.tsv").open(encoding="utf-8") as fh:
            trace1_rows = list(csv.DictReader(fh, delimiter="\t"))
        tasks = [row["name"].split(":")[-1].split()[0] for row in trace1_rows]
        self.assertEqual(tasks.count("INSPECT_GTDB_SYLDB"), 1)
        self.assertEqual(tasks.count("SYLPH_SCREEN"), 3)
        self.assertEqual(tasks.count("COLLECT_GTDB_HITS"), 1)
        self.assertEqual(tasks.count("FETCH_GTDB_GENOMES"), 1)
        self.assertEqual(tasks.count("PRODIGAL_PYRO"), 2)  # only the 2 detected genomes, NOT the decoys!
        self.assertEqual(tasks.count("MERGE_ANNOTATIONS"), 1)  # GTDB + KOfam uses canonical merge
        self.assertEqual(tasks.count("PROFILE_TAX"), 3)
        self.assertEqual(tasks.count("PROFILE_FUNC"), 3)
        self.assertEqual(tasks.count("MERGE_ARTIFACTS"), 1)

        # Verify ALL published build/prefilter evidence files survive (FETCH_GTDB_GENOMES does NOT overwrite parent!)
        pre_dir = outdir / "build" / "prefilter"
        for rel in (
            "syldb_inspect.json",
            "screens/mock A.sylph.tsv",
            "screens/mock-B.sylph.tsv",
            "screens/mock.C.sylph.tsv",
            "cohort_screen_summary.tsv",
            "selected_accessions.tsv",
            "deduplicated_accessions.tsv",
            "selection_stats.json",
            "fetched_inventory.json",
            "prefilter_metadata.json",
            "missing_accessions.tsv",
            "genomes/GCF_020181455.1.fna",
            "genomes/GCF_020353915.1.fna",
        ):
            self.assertTrue((pre_dir / rel).is_file(), f"Missing published prefilter artifact: {rel}")

        cfg = json.loads((outdir / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertTrue(cfg["gtdb_prefilter"]["enabled"])
        self.assertEqual(cfg["gtdb_prefilter"]["fetched"], 2)
        self.assertEqual(cfg["gtdb_prefilter"]["missing"], 0)
        self.assertEqual(cfg["gtdb_prefilter"]["n_samples_screened"], 3)
        self.assertEqual(cfg["gtdb_prefilter"]["syldb_inspect"]["k"], 31)
        self.assertEqual(cfg["gtdb_prefilter"]["syldb_inspect"]["c"], 200)
        self.assertEqual(cfg["gtdb_prefilter"]["thresholds"]["sylph_options"], "--no-ci")

        # Unchanged -resume caches all tasks AND preserves all 3 sample tags + published prefilter files
        self._run_nf("-resume", *args, "-with-trace", "all2.tsv")
        with (self.root / "all2.tsv").open(encoding="utf-8") as fh:
            trace2_rows = list(csv.DictReader(fh, delimiter="\t"))
        statuses = [row["status"] for row in trace2_rows]
        self.assertTrue(statuses and all(s == "CACHED" for s in statuses), statuses)
        self.assertEqual(
            sorted(row["name"].split("(", 1)[1].rstrip(")") for row in trace2_rows if "PROFILE_TAX" in row["name"]),
            ["mock A", "mock-B", "mock.C"],
        )
        self.assertTrue((pre_dir / "cohort_screen_summary.tsv").is_file())
        self.assertTrue((pre_dir / "syldb_inspect.json").is_file())

        # Same-size, same-mtime edit in 66-file mirror invalidates FETCH_GTDB_GENOMES under --full_db_checksum true!
        target_gz = mirror / "GCF_020181455.1.fna.gz"
        orig_st = target_gz.stat()
        new_gz_bytes = gzip.compress(b">c1\nATGTTT\n", mtime=0)
        self.assertEqual(len(new_gz_bytes), orig_st.st_size)
        target_gz.write_bytes(new_gz_bytes)
        os.utime(target_gz, ns=(orig_st.st_atime_ns, orig_st.st_mtime_ns))
        self._run_nf("-resume", *args, "-with-trace", "all3.tsv")
        trace3 = (self.root / "all3.tsv").read_text(encoding="utf-8")
        self.assertRegex(trace3, r"FETCH_GTDB_GENOMES.*COMPLETED")
        self.assertEqual((pre_dir / "genomes" / "GCF_020181455.1.fna").read_text(encoding="utf-8"), ">c1\nATGTTT\n")

    def test_empty_gtdb_fallback_with_mgnify_and_clustering_completes_without_denovo_tasks(self):
        reads_dir = self.root / "reads_fb"
        reads_dir.mkdir()
        (reads_dir / "r1.fq.gz").write_bytes(b"\x1f\x8b")
        (reads_dir / "r2.fq.gz").write_bytes(b"\x1f\x8b")
        sheet = self.root / "sheet_fb.csv"
        sheet.write_text("sample_id,fastq_1,fastq_2\ns1,reads_fb/r1.fq.gz,reads_fb/r2.fq.gz\n", encoding="utf-8")
        syldb = self.root / "gtdb_fb.syldb"
        syldb.write_bytes(b"SYLDB_FB")
        mirror = self.root / "mirror_fb"
        mirror.mkdir()
        meta_gz = self.root / "gtdb_meta.tsv.gz"
        _write_synthetic_gtdb_metadata(meta_gz)
        mg_dir = self.root / "mg_fb"
        mg_dir.mkdir()
        (mg_dir / "MGYG1.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")
        (mg_dir / "MGYG1.ffn").write_text(">MGYG1_1\nATGAAA\n", encoding="utf-8")
        (mg_dir / "MGYG1_eggNOG.tsv").write_text("#query\tKEGG_ko\nMGYG1_1\tko:K00001\n", encoding="utf-8")

        # Run with 0 Sylph hits + MGnify + --annotation_backend eggnog + --cluster_proteins true
        # with an explicit nonexistent --eggnog_db -> MUST succeed with 0 de-novo tasks!
        outdir = self.root / "res_fb"
        old_val = os.environ.get("TETHYS_MOCK_ZERO_HITS")
        os.environ["TETHYS_MOCK_ZERO_HITS"] = "1"
        try:
            self._run_nf(
                "--mode", "build",
                "--samplesheet", str(sheet),
                "--gtdb_syldb", str(syldb),
                "--gtdb_metadata", str(meta_gz),
                "--gtdb_genomes_dir", str(mirror),
                "--gtdb_fetch_source", "local_only",
                "--mgnify_dir", str(mg_dir),
                "--annotation_backend", "eggnog",
                "--eggnog_db", str(self.root / "nonexistent_eggnog_db"),
                "--cluster_proteins", "true",
                "--protein_clustering_mode", "exact",
                "--skip_checkm2", "true",
                "--outdir", str(outdir),
                "-with-trace", "fb.tsv",
            )
        finally:
            if old_val is None:
                os.environ.pop("TETHYS_MOCK_ZERO_HITS", None)
            else:
                os.environ["TETHYS_MOCK_ZERO_HITS"] = old_val

        with (self.root / "fb.tsv").open(encoding="utf-8") as fh:
            tasks = [row["name"].split(":")[-1].split()[0] for row in csv.DictReader(fh, delimiter="\t")]
        self.assertEqual(tasks.count("PRODIGAL_PYRO"), 0)
        self.assertEqual(tasks.count("CLUSTER_PROTEINS"), 0)
        self.assertEqual(tasks.count("VERIFY_EGGNOG_DB"), 0)
        self.assertEqual(tasks.count("EGGNOG_MAPPER"), 0)
        self.assertEqual(tasks.count("INGEST_MGNIFY"), 1)
        self.assertEqual(tasks.count("MERGE_ANNOTATIONS"), 1)
        cfg = json.loads((outdir / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertEqual(cfg["annotation_backend"], "eggnog")
        self.assertEqual([s["type"] for s in cfg["annotation_provenance"]["sources"]], ["mgnify_preannotated"])

    def test_prefilter_mode_and_preflight_guards(self):
        syldb = self.root / "gtdb.syldb"
        syldb.write_bytes(b"SYLDB_DUMMY")
        reads_dir = self.root / "reads"
        reads_dir.mkdir()
        (reads_dir / "r1.fq.gz").write_bytes(b"\x1f\x8b")
        (reads_dir / "r2.fq.gz").write_bytes(b"\x1f\x8b")
        sheet = self.root / "sheet.csv"
        sheet.write_text("sample_id,fastq_1,fastq_2\ns1,reads/r1.fq.gz,reads/r2.fq.gz\n", encoding="utf-8")

        # 1. --gtdb_syldb rejected in profile mode
        idx = self.root / "idx"
        idx.mkdir()
        (idx / "config.json").write_text("{}", encoding="utf-8")
        self._run_nf(
            "--mode", "profile",
            "--index_dir", str(idx),
            "--samplesheet", str(sheet),
            "--gtdb_syldb", str(syldb),
            expected_error="--gtdb_syldb",
        )

        # 2. --gtdb_strain_mode conspecific requires --gtdb_metadata
        self._run_nf(
            "--mode", "build",
            "--samplesheet", str(sheet),
            "--gtdb_syldb", str(syldb),
            "--gtdb_strain_mode", "conspecific",
            "--skip_checkm2", "true",
            expected_error="--gtdb_metadata",
        )

        # 3. --gtdb_fetch_source local_only requires --gtdb_genomes_dir (or --gtdb_cache_dir)
        self._run_nf(
            "--mode", "build",
            "--samplesheet", str(sheet),
            "--gtdb_syldb", str(syldb),
            "--gtdb_fetch_source", "local_only",
            "--skip_checkm2", "true",
            expected_error="--gtdb_genomes_dir",
        )

        # 4. --gtdb_syldb + --mgnify_dir with default kofamscan triggers mixed-annotation guard at preflight
        mg = self.root / "mg"
        mg.mkdir()
        self._run_nf(
            "--mode", "build",
            "--samplesheet", str(sheet),
            "--gtdb_syldb", str(syldb),
            "--mgnify_dir", str(mg),
            "--skip_checkm2", "true",
            expected_error="allow_mixed_annotations",
        )

        # 5. --gtdb_fetch_source gtdb_ftp without --gtdb_mirror_url fails with clear tarball guidance
        self._run_nf(
            "--mode", "build",
            "--samplesheet", str(sheet),
            "--gtdb_syldb", str(syldb),
            "--gtdb_fetch_source", "gtdb_ftp",
            "--skip_checkm2", "true",
            expected_error="tarballs",
        )

        # 6. Disallowed --prefilter_sylph_options rejected by allowlist
        mirror = self.root / "m_opt"
        mirror.mkdir()
        self._run_nf(
            "--mode", "build",
            "--samplesheet", str(sheet),
            "--gtdb_syldb", str(syldb),
            "--gtdb_genomes_dir", str(mirror),
            "--gtdb_fetch_source", "local_only",
            "--prefilter_sylph_options", "positional_hack",
            "--skip_checkm2", "true",
            expected_error="Unexpected positional argument",
        )


        # 7. Disallowed non-profile flag (--min-spacing) and incompatible read -c (> db c=200) rejected
        self._run_nf(
            "--mode", "build",
            "--samplesheet", str(sheet),
            "--gtdb_syldb", str(syldb),
            "--gtdb_genomes_dir", str(mirror),
            "--gtdb_fetch_source", "local_only",
            "--prefilter_sylph_options=--min-spacing 50",
            "--skip_checkm2", "true",
            expected_error="Disallowed flag",
        )
        self._run_nf(
            "--mode", "build",
            "--samplesheet", str(sheet),
            "--gtdb_syldb", str(syldb),
            "--gtdb_genomes_dir", str(mirror),
            "--gtdb_fetch_source", "local_only",
            "--prefilter_sylph_options=-c 500",
            "--skip_checkm2", "true",
            expected_error="Incompatible read subsampling -c 500",
        )

    def test_online_gtdb_cache_resume_caches_populated_and_invalidates_replacement(self):
        reads_dir = self.root / "reads_cache"
        reads_dir.mkdir()
        (reads_dir / "r1.fq.gz").write_bytes(b"\x1f\x8b")
        (reads_dir / "r2.fq.gz").write_bytes(b"\x1f\x8b")
        sheet = self.root / "sheet_cache.csv"
        sheet.write_text("sample_id,fastq_1,fastq_2\ns1,reads_cache/r1.fq.gz,reads_cache/r2.fq.gz\n", encoding="utf-8")
        syldb = self.root / "gtdb_k21.syldb"
        syldb.write_bytes(b"SYLDB_K21")
        serve_dir = self.root / "http_mirror"
        serve_dir.mkdir()
        (serve_dir / "GCF_020181455.1.fna.gz").write_bytes(gzip.compress(b">c1\nATGAAA\n", mtime=0))
        (serve_dir / "GCF_020353915.1.fna.gz").write_bytes(gzip.compress(b">c2\nATGCCC\n", mtime=0))
        kofam = self.root / "kofam_cache"
        kofam.mkdir()
        (kofam / ".stub").touch()

        real_cache = self.root / "real_cache"
        real_cache.mkdir()
        sym_cache = self.root / "sym_cache"
        sym_cache.symlink_to(real_cache)

        class MirrorHandler(http.server.SimpleHTTPRequestHandler):
            def __init__(self, *a, **kw):
                super().__init__(*a, directory=str(serve_dir), **kw)
            def log_message(self, fmt, *args):
                pass

        srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), MirrorHandler)
        t = threading.Thread(target=srv.serve_forever, daemon=True)
        t.start()
        self.addCleanup(srv.shutdown)
        self.addCleanup(srv.server_close)

        outdir = self.root / "res_cache"
        args = (
            "--mode", "build",
            "--samplesheet", str(sheet),
            "--gtdb_syldb", str(syldb),
            "--gtdb_fetch_source", "local_then_mirror",
            "--gtdb_mirror_url", f"http://127.0.0.1:{srv.server_address[1]}",
            "--gtdb_cache_dir", str(sym_cache),
            "--full_db_checksum", "true",
            "--kofam_db", str(kofam),
            "--skip_checkm2", "true",
            "--outdir", str(outdir),
        )
        old_k = os.environ.get("TETHYS_MOCK_SYLPH_K")
        old_c = os.environ.get("TETHYS_MOCK_SYLPH_C")
        os.environ["TETHYS_MOCK_SYLPH_K"] = "21"
        os.environ["TETHYS_MOCK_SYLPH_C"] = "100"
        try:
            # 1. Initial run populates symlinked cache (and verifies k=21, c=100 passed to sylph profile!)
            self._run_nf(*args, "-with-trace", "cache1.tsv")
            self.assertEqual((outdir / "build/prefilter/genomes/GCF_020181455.1.fna").read_text(encoding="utf-8"), ">c1\nATGAAA\n")

            # 2. Unchanged -resume MUST stay 100% CACHED even though Run 1 populated cache files
            self._run_nf("-resume", *args, "-with-trace", "cache2.tsv")
            with (self.root / "cache2.tsv").open(encoding="utf-8") as fh:
                statuses = [row["status"] for row in csv.DictReader(fh, delimiter="\t")]
            self.assertTrue(statuses and all(s == "CACHED" for s in statuses), statuses)

            # 3. Replace cached FASTA with same-size gzip & restored mtime -> MUST invalidate FETCH_GTDB_GENOMES!
            cached_gz = real_cache / "GCF_020181455.1.fna.gz"
            orig_st = cached_gz.stat()
            replacement_gz = gzip.compress(b">c1\nATGTTT\n", mtime=0)
            self.assertEqual(len(replacement_gz), orig_st.st_size)
            cached_gz.write_bytes(replacement_gz)
            os.utime(cached_gz, ns=(orig_st.st_atime_ns, orig_st.st_mtime_ns))
            self._run_nf("-resume", *args, "-with-trace", "cache3.tsv")
            trace3 = (self.root / "cache3.tsv").read_text(encoding="utf-8")
            self.assertRegex(trace3, r"FETCH_GTDB_GENOMES.*COMPLETED")
            self.assertEqual((outdir / "build/prefilter/genomes/GCF_020181455.1.fna").read_text(encoding="utf-8"), ">c1\nATGTTT\n")
        finally:
            if old_k is None:
                os.environ.pop("TETHYS_MOCK_SYLPH_K", None)
            else:
                os.environ["TETHYS_MOCK_SYLPH_K"] = old_k
            if old_c is None:
                os.environ.pop("TETHYS_MOCK_SYLPH_C", None)
            else:
                os.environ["TETHYS_MOCK_SYLPH_C"] = old_c


if __name__ == "__main__":
    unittest.main()
