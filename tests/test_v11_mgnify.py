import csv
import functools
import gzip
import http.server
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import threading
import unittest
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]
INGEST_SCRIPT = REPO / "bin" / "tethys-ingest-mgnify.py"
FETCH_SCRIPT = REPO / "bin" / "tethys-fetch-mgnify.py"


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
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write(text)


def _create_mgnify_ftp_bundle(root: Path) -> None:
    """Create a realistic 2-genome MGnify directory: nested FTP gzipped GFF+FNA + flat FFN + EBI sibling decoys."""
    # Genome 1: nested EBI FTP layout with gzipped assembly, GFF3 (+ and - strand, IUPAC R/Y, %3B attr, ##FASTA), eggNOG, FAA
    # Contig c1: 1..9 = ATGRYCAAA (len 9), 10..15 = TTTCAT (revcomp of TTTCAT = ATGAAA)
    g1_dir = root / "species_catalogue" / "MGYG0000000" / "MGYG000000001" / "genome"
    _write_gz(g1_dir / "MGYG000000001.fna.gz", ">c1\nATGRYCAAATTTCAT\n")
    _write_gz(
        g1_dir / "MGYG000000001.gff.gz",
        "##gff-version 3\n"
        "c1\tProdigal\tCDS\t1\t9\t.\t+\t0\tID=MGYG000000001_00001;product=foo%3Bbar%3Dbaz\n"
        "c1\tProdigal\tCDS\t10\t15\t.\t-\t0\tID=MGYG000000001_00002;locus_tag=MGYG000000001_00002\n"
        "##FASTA\n"
        ">c1\nATGRYCAAATTTCAT\n",
    )
    _write_gz(
        g1_dir / "MGYG000000001_eggNOG.tsv.gz",
        "## emapper-2.1.12\n"
        "#query\tseed_ortholog\tKEGG_ko\n"
        "MGYG000000001_00001\ts1\tko:K00001,ko:K00002\n"
        "MGYG000000001_00002\ts2\tko:K00003\n",
    )
    _write_gz(
        g1_dir / "MGYG000000001.faa.gz",
        ">MGYG000000001_00001\nMKT*\n>MGYG000000001_00002\nMK*\n",
    )
    # Non-assembly EBI sibling files that MUST be ignored
    (g1_dir / "MGYG000000001_rRNA.fasta").write_text(">rrna\nACGT\n", encoding="utf-8")
    (g1_dir / "MGYG000000001_pan-genome.fna").write_text(">pan\nACGT\n", encoding="utf-8")

    # Genome 2: flat layout with direct .ffn and zero KOs (all '-')
    g2_dir = root / "species_catalogue" / "MGYG0000000" / "MGYG000000002" / "genome"
    g2_dir.mkdir(parents=True, exist_ok=True)
    (g2_dir / "MGYG000000002.fna").write_text(">c2\nATGCCCGGG\n", encoding="utf-8")
    (g2_dir / "MGYG000000002.ffn").write_text(">MGYG000000002_00001\nATGCCCGGG\n", encoding="utf-8")
    (g2_dir / "MGYG000000002_eggNOG.tsv").write_text(
        "## emapper-2.1.12\n#query\tseed_ortholog\tKEGG_ko\nMGYG000000002_00001\ts0\t-\n",
        encoding="utf-8",
    )
    (g2_dir / "MGYG000000002.faa").write_text(">MGYG000000002_00001\nMPG*\n", encoding="utf-8")


class MgnifyIngestCliTests(unittest.TestCase):
    def _run_ingest(self, *args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, str(INGEST_SCRIPT), *args],
            env={**os.environ, "PYTHONPATH": str(REPO)},
            capture_output=True,
            text=True,
        )

    def test_ingest_dir_extracts_gff3_iupac_revcomp_ignores_siblings_and_handles_zero_ko(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            mgnify_root = tmp / "mgnify"
            _create_mgnify_ftp_bundle(mgnify_root)
            out_dir = tmp / "out"

            proc = self._run_ingest("--mgnify_dir", str(mgnify_root), "--require_faa", "-o", str(out_dir))
            self.assertEqual(proc.returncode, 0, proc.stderr)

            # Uncompressed assemblies & CDS emitted for both genomes (siblings ignored)
            self.assertEqual(
                sorted(p.name for p in (out_dir / "assemblies").iterdir()),
                ["MGYG000000001.fna", "MGYG000000002.fna"],
            )
            ffn1 = (out_dir / "cds" / "MGYG000000001.ffn").read_text(encoding="utf-8")
            self.assertIn(">MGYG000000001_00001\nATGRYCAAA\n", ffn1)
            # Minus strand 10..15 of ATGRYCAAATTTCAT is TTTCAT -> revcomp ATGAAA
            self.assertIn(">MGYG000000001_00002\nATGAAA\n", ffn1)

            with gzip.open(out_dir / "mgnify_annotations.tsv.gz", "rt", encoding="utf-8") as fh:
                rows = [l.strip().split("\t") for l in fh if l.strip()]
            self.assertEqual(rows[0], ["id_gene", "id_feature"])
            self.assertEqual(
                set(map(tuple, rows[1:])),
                {
                    ("MGYG000000001_00001", "K00001"),
                    ("MGYG000000001_00001", "K00002"),
                    ("MGYG000000001_00002", "K00003"),
                },
            )

            prov = json.loads((out_dir / "mgnify_provenance.json").read_text(encoding="utf-8"))
            self.assertEqual(prov["type"], "mgnify_preannotated")
            self.assertEqual(prov["n_genomes"], 2)
            self.assertEqual(prov["n_zero_ko_genomes"], 1)

    def test_ingest_dir_handles_combined_prok_and_euk_species_catalogues_and_companion_files(self):
        """Mixed prokaryotic + eukaryotic EBI species_catalogue layout under one --mgnify_dir."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            root = tmp / "mgnify_combined"

            # 1) Prokaryotic species rep with EBI v2.5 companion files (uncompressed)
            prok_dir = root / "human-skin" / "species_catalogue" / "MGYG0005142" / "MGYG000514283" / "genome"
            prok_dir.mkdir(parents=True)
            (prok_dir / "MGYG000514283.fna").write_text(">p1\nATGAAATTTGGG\n", encoding="utf-8")
            (prok_dir / "MGYG000514283.gff").write_text(
                "##gff-version 3\n"
                "p1\tProdigal\tCDS\t1\t9\t.\t+\t0\tID=MGYG000514283_00001;locus_tag=MGYG000514283_00001\n",
                encoding="utf-8",
            )
            (prok_dir / "MGYG000514283_eggNOG.tsv").write_text(
                "#query\tseed_ortholog\tKEGG_ko\nMGYG000514283_00001\ts1\tko:K00600\n",
                encoding="utf-8",
            )
            (prok_dir / "MGYG000514283.faa").write_text(">MGYG000514283_00001\nMKF\n", encoding="utf-8")
            # Real EBI prokaryotic companion files that MUST be ignored
            for extra in (
                "MGYG000514283_rRNAs.fasta",
                "MGYG000514283_antismash.gff",
                "MGYG000514283_crisprcasfinder.gff",
                "MGYG000514283_dbcan.gff",
                "MGYG000514283_defense_finder.gff",
                "MGYG000514283_gecco.gff",
                "MGYG000514283_mobilome.gff",
                "MGYG000514283_sanntis.gff",
            ):
                (prok_dir / extra).write_text("ignored\n", encoding="utf-8")

            # 2) Eukaryotic species rep (BRAKER/AUGUSTUS multi-exon CDSs with per-exon IDs and shared Parent=*.t1)
            # Contig e1 (len 24):
            #   + strand gene .t1: exon1=1..3 (ATG) + intron 4..6 (NNN) + exon2=7..9 (CCC) -> ATGCC C => ATGCCC
            #   - strand gene .t2: exon1=10..12 (TTT) + intron 13..15 (NNN) + exon2=16..18 (CAT)
            #                      transcript order (descending): revcomp(16..18=CAT -> ATG) + revcomp(10..12=TTT -> AAA) = ATGAAA
            euk_dir = root / "human-skin-eukaryotes" / "species_catalogue" / "MGYG0005359" / "MGYG000535940" / "genome"
            _write_gz(euk_dir / "MGYG000535940.fna.gz", ">e1\nATGNNNCCCTTTNNNCATGGGGGG\n")
            _write_gz(
                euk_dir / "MGYG000535940.gff.gz",
                "##gff-version 3\n"
                "e1\tAUGUSTUS\tgene\t1\t9\t.\t+\t.\tID=MGYG000535940_00001\n"
                "e1\tAUGUSTUS\tmRNA\t1\t9\t1\t+\t.\tID=MGYG000535940_00001.t1;Parent=MGYG000535940_00001\n"
                "e1\tAUGUSTUS\tCDS\t1\t3\t1\t+\t0\tID=MGYG000535940_00001.t1.CDS1;Parent=MGYG000535940_00001.t1\n"
                "e1\tAUGUSTUS\tCDS\t7\t9\t1\t+\t0\tID=MGYG000535940_00001.t1.CDS2;Parent=MGYG000535940_00001.t1\n"
                "e1\tAUGUSTUS\tgene\t10\t18\t.\t-\t.\tID=MGYG000535940_00002\n"
                "e1\tAUGUSTUS\tmRNA\t10\t18\t1\t-\t.\tID=MGYG000535940_00002.t1;Parent=MGYG000535940_00002\n"
                "e1\tAUGUSTUS\tCDS\t10\t12\t1\t-\t0\tID=MGYG000535940_00002.t1.CDS1;Parent=MGYG000535940_00002.t1\n"
                "e1\tAUGUSTUS\tCDS\t16\t18\t1\t-\t0\tID=MGYG000535940_00002.t1.CDS2;Parent=MGYG000535940_00002.t1\n",
            )
            _write_gz(
                euk_dir / "MGYG000535940_eggNOG.tsv.gz",
                "#query\tseed_ortholog\tKEGG_ko\n"
                "MGYG000535940_00001.t1\ts1\tko:K17769\n"
                "MGYG000535940_00002.t1\ts2\tko:K11322\n",
            )
            _write_gz(
                euk_dir / "MGYG000535940.faa.gz",
                ">MGYG000535940_00001.t1\nMP\n>MGYG000535940_00002.t1\nMK\n",
            )
            # Real EBI eukaryotic companion files that MUST be ignored
            for extra in (
                "MGYG000535940_rRNAs.fasta.gz",
                "MGYG000535940_braker.gff.gz",
                "MGYG000535940_metaeuk.gff.gz",
                "MGYG000535940_dbcan.gff.gz",
            ):
                _write_gz(euk_dir / extra, "ignored\n")

            out_dir = tmp / "out"
            proc = self._run_ingest("--mgnify_dir", str(root), "--require_faa", "-o", str(out_dir))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                sorted(p.name for p in (out_dir / "assemblies").iterdir()),
                ["MGYG000514283.fna", "MGYG000535940.fna"],
            )
            euk_ffn = (out_dir / "cds" / "MGYG000535940.ffn").read_text(encoding="utf-8")
            self.assertEqual(
                euk_ffn,
                ">MGYG000535940_00001.t1\nATGCCC\n>MGYG000535940_00002.t1\nATGAAA\n",
            )
            with gzip.open(out_dir / "mgnify_annotations.tsv.gz", "rt", encoding="utf-8") as fh:
                rows = [l.strip().split("\t") for l in fh if l.strip()]
            self.assertEqual(
                set(map(tuple, rows[1:])),
                {
                    ("MGYG000514283_00001", "K00600"),
                    ("MGYG000535940_00001.t1", "K17769"),
                    ("MGYG000535940_00002.t1", "K11322"),
                },
            )

    def test_ingest_manifest_supports_relative_paths_and_split_cds(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            data = tmp / "bundle"
            data.mkdir()
            # Contig: 1..3=ATG, 4..6=NNN, 7..9=AAA -> split CDS (1..3 + 7..9) = ATGAAA
            (data / "g1.fna").write_text(">c1\nATGNNNAAA\n", encoding="utf-8")
            (data / "g1.gff").write_text(
                "##gff-version 3\n"
                "c1\tProkka\tCDS\t1\t3\t.\t+\t0\tID=cds1;locus_tag=LT_001\n"
                "c1\tProkka\tCDS\t7\t9\t.\t+\t0\tID=cds1;locus_tag=LT_001\n",
                encoding="utf-8",
            )
            # eggNOG uses locus_tag LT_001 instead of ID=cds1 -> must resolve unambiguously to LT_001
            (data / "g1_eggNOG.tsv").write_text(
                "#query\tKEGG_ko\nLT_001\tko:K00010\n",
                encoding="utf-8",
            )
            manifest = tmp / "mgnify_manifest.csv"
            manifest.write_text(
                "genome_id,assembly,eggnog_tsv,gff,ffn,faa,mgnify_species_id,eggnog_db_version,catalog_version\n"
                "MGYG010,bundle/g1.fna,bundle/g1_eggNOG.tsv,bundle/g1.gff,,,MGYG010,5.0.2,uhgg-v2.0.2\n",
                encoding="utf-8",
            )
            out_dir = tmp / "out"
            proc = self._run_ingest("--mgnify_manifest", str(manifest), "-o", str(out_dir))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                (out_dir / "cds" / "MGYG010.ffn").read_text(encoding="utf-8"),
                ">LT_001\nATGAAA\n",
            )
            prov = json.loads((out_dir / "mgnify_provenance.json").read_text(encoding="utf-8"))
            self.assertEqual(prov["catalog_version"], "uhgg-v2.0.2")
            self.assertEqual(prov["db_version"], "5.0.2")

            # Missing FAA when --require_faa is set must fail fast
            proc_no_faa = self._run_ingest("--mgnify_manifest", str(manifest), "--require_faa", "-o", str(tmp / "out2"))
            self.assertNotEqual(proc_no_faa.returncode, 0)
            self.assertIn("faa", proc_no_faa.stderr.lower())

            # Mismatched .faa (missing CDS gene ID) must fail validation
            (data / "bad.faa").write_text(">OTHER_GENE\nMKT*\n", encoding="utf-8")
            bad_mf = tmp / "bad_faa.csv"
            bad_mf.write_text(
                "genome_id,assembly,eggnog_tsv,gff,ffn,faa\n"
                "MGYG010,bundle/g1.fna,bundle/g1_eggNOG.tsv,bundle/g1.gff,,bundle/bad.faa\n",
                encoding="utf-8",
            )
            p_bad_faa = self._run_ingest("--mgnify_manifest", str(bad_mf), "-o", str(tmp / "out_bad_faa"))
            self.assertNotEqual(p_bad_faa.returncode, 0)
            self.assertIn("do not match CDS", p_bad_faa.stderr)

            # Superset .faa (contains every extracted CDS plus extra .faa-only proteins,
            # as seen in real EBI skin genomes) must warn on stderr and succeed
            (data / "superset.faa").write_text(
                ">LT_001\nMKT*\n>EXTRA_ONLY_IN_FAA\nMGG*\n", encoding="utf-8"
            )
            sup_mf = tmp / "sup_faa.csv"
            sup_mf.write_text(
                "genome_id,assembly,eggnog_tsv,gff,ffn,faa\n"
                "MGYG010,bundle/g1.fna,bundle/g1_eggNOG.tsv,bundle/g1.gff,,bundle/superset.faa\n",
                encoding="utf-8",
            )
            p_sup_faa = self._run_ingest(
                "--mgnify_manifest", str(sup_mf), "--require_faa", "-o", str(tmp / "out_sup_faa")
            )
            self.assertEqual(p_sup_faa.returncode, 0, msg=p_sup_faa.stderr)
            self.assertIn("extra protein(s)", p_sup_faa.stderr)
            self.assertTrue((tmp / "out_sup_faa" / "faa" / "MGYG010.faa").is_file())

            # GFF3 phase '.' and overlapping split CDS must be rejected
            (data / "bad_phase.gff").write_text(
                "##gff-version 3\nc1\tProkka\tCDS\t1\t6\t.\t+\t.\tID=cds1;locus_tag=LT_001\n",
                encoding="utf-8",
            )
            bad_ph_mf = tmp / "bad_phase.csv"
            bad_ph_mf.write_text(
                "genome_id,assembly,eggnog_tsv,gff\n"
                "MGYG010,bundle/g1.fna,bundle/g1_eggNOG.tsv,bundle/bad_phase.gff\n",
                encoding="utf-8",
            )
            p_ph = self._run_ingest("--mgnify_manifest", str(bad_ph_mf), "-o", str(tmp / "out_ph"))
            self.assertNotEqual(p_ph.returncode, 0)
            self.assertIn("phase", p_ph.stderr.lower())

            (data / "overlap.gff").write_text(
                "##gff-version 3\n"
                "c1\tProkka\tCDS\t1\t5\t.\t+\t0\tID=cds1;locus_tag=LT_001\n"
                "c1\tProkka\tCDS\t4\t9\t.\t+\t0\tID=cds1;locus_tag=LT_001\n",
                encoding="utf-8",
            )
            ov_mf = tmp / "ov.csv"
            ov_mf.write_text(
                "genome_id,assembly,eggnog_tsv,gff\n"
                "MGYG010,bundle/g1.fna,bundle/g1_eggNOG.tsv,bundle/overlap.gff\n",
                encoding="utf-8",
            )
            p_ov = self._run_ingest("--mgnify_manifest", str(ov_mf), "-o", str(tmp / "out_ov"))
            self.assertNotEqual(p_ov.returncode, 0)
            self.assertIn("Overlapping", p_ov.stderr)

            # Disjoint CDSs carrying ID=x;Parent=a and locus_tag=x;Parent=b must NOT merge into one feature
            (data / "alias_merge.gff").write_text(
                "##gff-version 3\n"
                "c1\tProkka\tCDS\t1\t3\t.\t+\t0\tID=x;Parent=a\n"
                "c1\tProkka\tCDS\t7\t9\t.\t+\t0\tlocus_tag=x;Parent=b\n",
                encoding="utf-8",
            )
            (data / "alias_egg.tsv").write_text("#query\tKEGG_ko\nx\tko:K00010\n", encoding="utf-8")
            am_mf = tmp / "alias_merge.csv"
            am_mf.write_text(
                "genome_id,assembly,eggnog_tsv,gff\n"
                "MGYG010,bundle/g1.fna,bundle/alias_egg.tsv,bundle/alias_merge.gff\n",
                encoding="utf-8",
            )
            p_am = self._run_ingest("--mgnify_manifest", str(am_mf), "-o", str(tmp / "out_am"))
            self.assertNotEqual(p_am.returncode, 0)
            self.assertIn("collision", p_am.stderr.lower())

    def test_ingest_rejects_ambiguous_variants_unmapped_kos_and_bad_gff_bounds(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            # Case 1: both .fna and .fna.gz present -> ambiguous variant
            d1 = tmp / "ambig"
            d1.mkdir()
            (d1 / "M1.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")
            _write_gz(d1 / "M1.fna.gz", ">c1\nATGAAA\n")
            (d1 / "M1.ffn").write_text(">M1_1\nATGAAA\n", encoding="utf-8")
            (d1 / "M1_eggNOG.tsv").write_text("#query\tKEGG_ko\nM1_1\tK00001\n", encoding="utf-8")
            p1 = self._run_ingest("--mgnify_dir", str(d1), "-o", str(tmp / "o1"))
            self.assertNotEqual(p1.returncode, 0)

            # Case 2: KO query missing from supplied .ffn -> must fail fast (100% resolution)
            d2 = tmp / "unmapped"
            d2.mkdir()
            (d2 / "M2.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")
            (d2 / "M2.ffn").write_text(">M2_1\nATGAAA\n", encoding="utf-8")
            (d2 / "M2_eggNOG.tsv").write_text("#query\tKEGG_ko\nM2_1\tK00001\nM2_999\tK00002\n", encoding="utf-8")
            p2 = self._run_ingest("--mgnify_dir", str(d2), "-o", str(tmp / "o2"))
            self.assertNotEqual(p2.returncode, 0)
            self.assertIn("M2_999", p2.stderr)

            # Case 3: out-of-bounds GFF3 coordinate -> must fail fast
            d3 = tmp / "bounds"
            d3.mkdir()
            (d3 / "M3.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")
            (d3 / "M3.gff").write_text("c1\tP\tCDS\t1\t999\t.\t+\t0\tID=M3_1\n", encoding="utf-8")
            (d3 / "M3_eggNOG.tsv").write_text("#query\tKEGG_ko\nM3_1\tK00001\n", encoding="utf-8")
            p3 = self._run_ingest("--mgnify_dir", str(d3), "-o", str(tmp / "o3"))
            self.assertNotEqual(p3.returncode, 0)


class MgnifyWorkflowTests(unittest.TestCase):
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

        (scripts / "emapper.py").write_text(
            f"#!{sys.executable}\n"
            "import sys\nfrom pathlib import Path\n"
            "if '--version' in sys.argv:\n"
            "    print('emapper-2.1.12'); sys.exit(0)\n"
            "inp = Path(sys.argv[sys.argv.index('-i') + 1])\n"
            "out_prefix = sys.argv[sys.argv.index('-o') + 1]\n"
            "out_dir = Path(sys.argv[sys.argv.index('--output_dir') + 1])\n"
            "out_dir.mkdir(parents=True, exist_ok=True)\n"
            "ids = [l[1:].split()[0] for l in inp.read_text().splitlines() if l.startswith('>')]\n"
            "lines = ['## emapper-2.1.12', '#query\\tseed_ortholog\\tKEGG_ko']\n"
            "for q in ids: lines.append(f'{q}\\ts1\\tko:K00009')\n"
            "(out_dir / f'{out_prefix}.emapper.annotations').write_text('\\n'.join(lines) + '\\n')\n",
            encoding="utf-8",
        )
        (scripts / "emapper.py").chmod(0o755)

        (scripts / "exec_annotation").write_text(
            f"#!{sys.executable}\n"
            "import sys\nfrom pathlib import Path\n"
            "if '--version' in sys.argv:\n"
            "    print('exec_annotation 1.3.0'); sys.exit(0)\n"
            "out = Path(sys.argv[sys.argv.index('-o') + 1])\n"
            "inp = Path(sys.argv[-1])\n"
            "ids = [l[1:].split()[0] for l in inp.read_text().splitlines() if l.startswith('>')]\n"
            "lines = ['#\\tgene name\\tKO\\tthrshld\\tscore\\tE-value\\tKO definition']\n"
            "for q in ids: lines.append(f'*\\t{q}\\tK00009\\t100.0\\t150.0\\t1e-40\\tdesc')\n"
            "out.write_text('\\n'.join(lines) + '\\n')\n",
            encoding="utf-8",
        )
        (scripts / "exec_annotation").chmod(0o755)

        (scripts / "tethys-preprocess.py").write_text(
            f"#!{sys.executable}\n"
            "import argparse, csv, gzip, json, shutil\nfrom pathlib import Path\n"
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
            "    shutil.copyfile(args.annotation_metadata, out / 'annotation_metadata.json')\n"
            "(out / 'preprocess_flags.json').write_text(json.dumps({'strict_annotations': bool(args.strict_annotations)}))\n",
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
            "cfg = {'contains_pathways': False, 'contains_genome_cluster_mapping': True, '_test_genomes_arg': args.genomes}\n"
            "if args.annotation_metadata:\n"
            "    cfg.update(json.loads(Path(args.annotation_metadata).read_text()))\n"
            "(idx / 'config.json').write_text(json.dumps(cfg, indent=2))\n",
            encoding="utf-8",
        )

    def _run_nf(self, *args, expected_error: str | None = None, extra_env: dict[str, str] | None = None):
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
            **(extra_env or {}),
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

    def test_mgnify_only_bypasses_prodigal_and_annotation_backends(self):
        mgnify_dir = self.root / "mgnify"
        _create_mgnify_ftp_bundle(mgnify_dir)
        outdir = self.root / "res_mgnify_only"

        self._run_nf(
            "--mode", "build",
            "--mgnify_dir", str(mgnify_dir),
            "--skip_checkm2", "true",
            "--outdir", str(outdir),
            "-with-trace", "mgnify_only.tsv",
        )

        with (self.root / "mgnify_only.tsv").open(encoding="utf-8") as fh:
            tasks = [row["name"].split(":")[-1].split()[0] for row in csv.DictReader(fh, delimiter="\t")]
        self.assertEqual(tasks.count("INGEST_MGNIFY"), 1)
        self.assertEqual(tasks.count("PRODIGAL_PYRO"), 0)
        self.assertEqual(tasks.count("KOFAM_SCAN"), 0)
        self.assertEqual(tasks.count("EGGNOG_MAPPER"), 0)
        self.assertEqual(tasks.count("VERIFY_KOFAM_DB"), 0)
        self.assertEqual(tasks.count("VERIFY_EGGNOG_DB"), 0)
        self.assertEqual(tasks.count("CLUSTER_SKANI"), 1)
        self.assertEqual(tasks.count("TETHYS_INDEX"), 1)

        cfg = json.loads((outdir / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertEqual(cfg["annotation_backend"], "eggnog")
        self.assertEqual([s["type"] for s in cfg["annotation_provenance"]["sources"]], ["mgnify_preannotated"])

    def test_mixed_annotation_guard_rejects_default_allows_eggnog_and_allows_override(self):
        mgnify_dir = self.root / "mgnify"
        _create_mgnify_ftp_bundle(mgnify_dir)
        mag_dir = self.root / "mags"
        mag_dir.mkdir()
        (mag_dir / "study_mag_1.fna").write_text(">c1\nATGAAAACC\n", encoding="utf-8")

        # 1. Default kofamscan + mgnify -> MUST fail at preflight with 0 tasks
        self._run_nf(
            "--mode", "build",
            "--genomes_dir", str(mag_dir),
            "--mgnify_dir", str(mgnify_dir),
            "--skip_checkm2", "true",
            "--outdir", str(self.root / "res_reject"),
            expected_error="allow_mixed_annotations",
        )
        self.assertFalse((self.root / "res_reject").exists())

        # 2. Parity with --annotation_backend eggnog -> succeeds without override
        eggnog_db = self.root / "eggnog_db"
        eggnog_db.mkdir()
        conn = sqlite3.connect(eggnog_db / "eggnog.db")
        conn.execute("CREATE TABLE version (version TEXT)")
        conn.execute("INSERT INTO version VALUES ('5.0.2')")
        conn.commit()
        conn.close()
        (eggnog_db / "eggnog.taxa.db").write_bytes(b"taxa")
        (eggnog_db / "eggnog.taxa.db.traverse.pkl").write_bytes(b"traverse")
        (eggnog_db / "eggnog_proteins.dmnd").write_bytes(b"dmnd")

        out_parity = self.root / "res_parity"
        self._run_nf(
            "--mode", "build",
            "--genomes_dir", str(mag_dir),
            "--mgnify_dir", str(mgnify_dir),
            "--annotation_backend", "eggnog",
            "--eggnog_db", str(eggnog_db),
            "--skip_checkm2", "true",
            "--outdir", str(out_parity),
            "-with-trace", "parity.tsv",
        )
        with (self.root / "parity.tsv").open(encoding="utf-8") as fh:
            tasks = [row["name"].split(":")[-1].split()[0] for row in csv.DictReader(fh, delimiter="\t")]
        self.assertEqual(tasks.count("PRODIGAL_PYRO"), 1)  # Only study_mag_1, NOT the 2 MGnify genomes!
        self.assertEqual(tasks.count("EGGNOG_MAPPER"), 1)
        cfg_p = json.loads((out_parity / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertEqual(cfg_p["annotation_backend"], "eggnog")
        self.assertFalse(cfg_p["annotation_provenance"]["mixed_annotations_override"])
        self.assertEqual(
            {s["type"] for s in cfg_p["annotation_provenance"]["sources"]},
            {"de_novo", "mgnify_preannotated"},
        )

        # 3. Explicit --allow_mixed_annotations true with kofamscan -> succeeds and marks mixed
        kofam_db = self.root / "kofam_stub"
        kofam_db.mkdir()
        (kofam_db / ".stub").touch()
        out_mixed = self.root / "res_mixed"
        self._run_nf(
            "--mode", "build",
            "--genomes_dir", str(mag_dir),
            "--mgnify_dir", str(mgnify_dir),
            "--kofam_db", str(kofam_db),
            "--allow_mixed_annotations", "true",
            "--skip_checkm2", "true",
            "--outdir", str(out_mixed),
        )
        cfg_m = json.loads((out_mixed / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertEqual(cfg_m["annotation_backend"], "mixed")
        self.assertTrue(cfg_m["annotation_provenance"]["mixed_annotations_override"])
        self.assertTrue((out_mixed / "build/tethys/genome_annotation_sources.tsv").is_file())

        # 4. Clustered de-novo (exact) + MGnify + gzipped --mgnify_metadata (no gene_inventory.tsv.gz staging collision!)
        mg_meta_gz = self.root / "mgnify_meta.tsv.gz"
        _write_gz(mg_meta_gz, "Genome\tSpecies_rep\nMGYG000000001\tMGYG000000001\n")
        out_clustered_mg = self.root / "res_clustered_mg"
        clustered_args = (
            "--mode", "build",
            "--genomes_dir", str(mag_dir),
            "--mgnify_dir", str(mgnify_dir),
            "--mgnify_metadata", str(mg_meta_gz),
            "--annotation_backend", "eggnog",
            "--eggnog_db", str(eggnog_db),
            "--cluster_proteins", "true",
            "--protein_clustering_mode", "exact",
            "--skip_checkm2", "true",
            "--outdir", str(out_clustered_mg),
        )
        self._run_nf(*clustered_args, "-with-trace", "cl_mg_1.tsv")
        cfg_cm = json.loads((out_clustered_mg / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertEqual(cfg_cm["annotation_backend"], "eggnog")
        self.assertTrue(cfg_cm["annotation_provenance"]["protein_clustering"]["enabled"])
        mg_src = next(s for s in cfg_cm["annotation_provenance"]["sources"] if s["type"] == "mgnify_preannotated")
        self.assertEqual(mg_src["species_ids"].get("MGYG000000001"), "MGYG000000001")

        # 5. Editing a nested MGnify file invalidates INGEST_MGNIFY on -resume
        nested_egg = next(mgnify_dir.rglob("MGYG000000002_eggNOG.tsv*"))
        nested_egg.write_text(
            "## emapper-2.1.12\n#query\tseed_ortholog\tKEGG_ko\nMGYG000000002_00001\ts1\tko:K00099\n",
            encoding="utf-8",
        )
        self._run_nf("-resume", *clustered_args, "-with-trace", "cl_mg_2.tsv")
        trace_mg2 = (self.root / "cl_mg_2.tsv").read_text(encoding="utf-8")
        self.assertRegex(trace_mg2, r"INGEST_MGNIFY.*COMPLETED")
        with gzip.open(out_clustered_mg / "build/tethys/annotations.tsv.gz", "rt", encoding="utf-8") as fh:
            ann_text = fh.read()
        self.assertIn("MGYG000000002_00001\tK00099", ann_text)

    def test_mgnify_manifest_workflow_collision_guard_and_awsbatch_rejection(self):
        bundle_dir = self.root / "manifest_bundle"
        bundle_dir.mkdir()
        (bundle_dir / "MGYG001.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")
        (bundle_dir / "MGYG001.ffn").write_text(">MGYG001_1\nATGAAA\n", encoding="utf-8")
        (bundle_dir / "MGYG001_eggNOG.tsv").write_text("#query\tKEGG_ko\nMGYG001_1\tko:K00001\n", encoding="utf-8")
        manifest = self.root / "mgnify.csv"
        manifest.write_text(
            "genome_id,assembly,eggnog_tsv,gff,ffn,faa\n"
            "MGYG001,manifest_bundle/MGYG001.fna,manifest_bundle/MGYG001_eggNOG.tsv,,manifest_bundle/MGYG001.ffn,\n",
            encoding="utf-8",
        )
        out_mf = self.root / "res_manifest"
        mf_args = (
            "--mode", "build",
            "--mgnify_manifest", str(manifest),
            "--full_db_checksum", "true",
            "--skip_checkm2", "true",
            "--outdir", str(out_mf),
        )
        self._run_nf(*mf_args, "-with-trace", "mf1.tsv")
        cfg = json.loads((out_mf / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertEqual(cfg["annotation_backend"], "eggnog")

        # Same-size, restored-mtime edit to a manifest-referenced eggNOG TSV MUST invalidate INGEST_MGNIFY on -resume
        egg_member = bundle_dir / "MGYG001_eggNOG.tsv"
        orig_st = egg_member.stat()
        new_egg = "#query\tKEGG_ko\nMGYG001_1\tko:K00099\n"
        self.assertEqual(len(new_egg.encode("utf-8")), orig_st.st_size)
        egg_member.write_text(new_egg, encoding="utf-8")
        os.utime(egg_member, ns=(orig_st.st_atime_ns, orig_st.st_mtime_ns))
        self._run_nf("-resume", *mf_args, "-with-trace", "mf2.tsv")
        trace_mf2 = (self.root / "mf2.tsv").read_text(encoding="utf-8")
        self.assertRegex(trace_mf2, r"INGEST_MGNIFY.*COMPLETED")
        with gzip.open(out_mf / "build/tethys/annotations.tsv.gz", "rt", encoding="utf-8") as fh:
            ann_mf2 = fh.read()
        self.assertIn("MGYG001_1\tK00099", ann_mf2)
        self.assertNotIn("MGYG001_1\tK00001", ann_mf2)

        # Verify docker profile emits :ro mounts for BOTH --mgnify_manifest AND referenced bundle files
        docker_cfg = self.root / "docker_probe.config"
        docker_cfg.write_text(
            f"includeConfig '{REPO / 'conf' / 'docker.config'}'\n"
            f"params.mgnify_manifest = '{manifest}'\n",
            encoding="utf-8",
        )
        docker_bin = self.root / "bin" / "docker"
        docker_log = self.root / "docker_args.log"
        docker_bin.write_text(
            f"#!{sys.executable}\n"
            "import sys\n"
            f"with open({str(docker_log)!r}, 'a', encoding='utf-8') as fh:\n"
            "    fh.write(' '.join(sys.argv[1:]) + '\\n')\n"
            "sys.exit(99 if (len(sys.argv) > 1 and sys.argv[1] == 'run') else 0)\n",
            encoding="utf-8",
        )
        docker_bin.chmod(0o755)
        env_dk = {
            **os.environ,
            "PATH": f"{self.root / 'bin'}:{os.environ.get('PATH', '')}",
            "NXF_OFFLINE": "true",
            "NXF_DISABLE_CHECK_LATEST": "true",
        }
        pw_probe = self.root / "pathway_probe.pkl.gz"
        pw_probe.write_bytes(b"stub-pathway")
        subprocess.run(
            [
                "nextflow", "run", "main.nf",
                "-c", str(docker_cfg),
                "-ansi-log", "false",
                "--mode", "build",
                "--mgnify_manifest", str(manifest),
                "--pathway_db", str(pw_probe),
                "--skip_checkm2", "true",
                "--outdir", str(self.root / "res_docker_probe"),
            ],
            cwd=self.root,
            env=env_dk,
            capture_output=True,
            text=True,
            timeout=90,
        )
        self.assertTrue(docker_log.is_file(), "Expected mock docker to be invoked for INGEST_MGNIFY")
        dk_runs = [ln for ln in docker_log.read_text(encoding="utf-8").splitlines() if ln.startswith("run ")]
        self.assertTrue(dk_runs, f"Expected a 'docker run' call, got: {docker_log.read_text(encoding='utf-8')!r}")
        dk_cmd = dk_runs[0].replace("'", "")
        for expected_ro in (manifest.resolve(), (bundle_dir / "MGYG001.fna").resolve(), (bundle_dir / "MGYG001.ffn").resolve(), egg_member.resolve()):
            self.assertIn(f"{expected_ro}:{expected_ro}:ro", dk_cmd)
        docker_bin.unlink()

        # Cross-source genome ID collision (same ID in --genomes_dir and --mgnify_manifest) -> must fail
        dup_mag_dir = self.root / "dup_mags"
        dup_mag_dir.mkdir()
        (dup_mag_dir / "MGYG001.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")
        kofam_stub = self.root / "kofam_stub2"
        kofam_stub.mkdir()
        (kofam_stub / ".stub").touch()
        self._run_nf(
            "--mode", "build",
            "--genomes_dir", str(dup_mag_dir),
            "--mgnify_manifest", str(manifest),
            "--kofam_db", str(kofam_stub),
            "--allow_mixed_annotations", "true",
            "--skip_checkm2", "true",
            "--outdir", str(self.root / "res_collision"),
            expected_error="Duplicate genome",
        )

        # awsbatch rejects --mgnify_dir and --allow_mixed_annotations
        aws_cfg = self.root / "aws_m2.config"
        aws_cfg.write_text("profiles { awsbatch { process.executor = 'local' } }\n", encoding="utf-8")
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
                "nextflow", "run", "main.nf", "-c", str(aws_cfg), "-profile", "awsbatch",
                "-ansi-log", "false", "--mode", "build", "--skip_checkm2", "true",
                "--mgnify_manifest", str(manifest),
            ],
            cwd=self.root,
            env=env,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=60,
        )
        self.assertNotEqual(res.returncode, 0, res.stdout)
        self.assertIn("not supported on awsbatch", res.stdout.lower())

    def test_mgnify_catalogues_end_to_end_and_guards(self):
        srv_root = self.root / "mock_ebi_ftp"
        _build_mock_ebi_ftp(srv_root)
        server, base_url, _ = _start_mock_http_server(srv_root)
        self.addCleanup(server.shutdown)
        self.addCleanup(server.server_close)

        cache_dir = self.root / "mgnify_cache"
        outdir = self.root / "res_mgnify_catalogues"
        self._run_nf(
            "--mode", "build",
            "--mgnify_catalogues", "human-skin-v1-0,human-oral/v1.0.1",
            "--mgnify_cache_dir", str(cache_dir),
            "--skip_checkm2", "true",
            "--outdir", str(outdir),
            "-with-trace", "mg_cat.tsv",
            extra_env={"TETHYS_MGNIFY_BASE_URL": base_url},
        )
        trace = (self.root / "mg_cat.tsv").read_text(encoding="utf-8")
        self.assertIn("FETCH_MGNIFY_CATALOGUES", trace)
        self.assertIn("INGEST_MGNIFY", trace)
        self.assertNotIn("PRODIGAL_PYRO", trace)
        self.assertNotIn("KOFAM_SCAN", trace)

        prov = json.loads((outdir / "build/mgnify/mgnify_provenance.json").read_text(encoding="utf-8"))
        self.assertEqual(prov["n_genomes"], 2)
        self.assertEqual(prov["catalog_version"], "human-oral/v1.0.1,human-skin/v1.0")
        self.assertEqual(prov["species_ids"]["MGYG000514283"], "MGYG000514283")
        self.assertEqual(prov["species_ids"]["MGYG000298013"], "MGYG000298013")

        with gzip.open(outdir / "build/tethys/annotations.tsv.gz", "rt", encoding="utf-8") as fh:
            ann = fh.read()
        self.assertIn("MGYG000514283_00001\tK00001", ann)
        self.assertIn("MGYG000298013_00001\tK00002", ann)

        # Verify TETHYS_PREPROCESS enforced --strict_annotations and TETHYS_INDEX used staged-genomes.tsv
        prep_flags = json.loads((outdir / "build/tethys/preprocess/preprocess_flags.json").read_text(encoding="utf-8"))
        self.assertTrue(prep_flags["strict_annotations"])
        idx_cfg = json.loads((outdir / "build/tethys/index/config.json").read_text(encoding="utf-8"))
        self.assertEqual(idx_cfg["_test_genomes_arg"], "staged-genomes.tsv")

        # Preflight guards: mutual exclusivity, invalid slug, invalid mode
        mg_dir = self.root / "dummy_mg_dir"
        mg_dir.mkdir()
        self._run_nf(
            "--mode", "build",
            "--mgnify_catalogues", "human-skin-v1-0",
            "--mgnify_dir", str(mg_dir),
            "--skip_checkm2", "true",
            "--outdir", str(self.root / "res_cat_excl"),
            expected_error="Provide only one of --mgnify_dir, --mgnify_manifest, or --mgnify_catalogues",
        )
        self._run_nf(
            "--mode", "build",
            "--mgnify_catalogues", "../bad-catalogue",
            "--skip_checkm2", "true",
            "--outdir", str(self.root / "res_cat_bad"),
            expected_error="Invalid",
        )
        self._run_nf(
            "--mode", "profile",
            "--mgnify_catalogues", "human-skin-v1-0",
            "--index_dir", str(outdir / "build/tethys/index"),
            "--skip_checkm2", "true",
            "--outdir", str(self.root / "res_cat_prof"),
            expected_error="only valid in --mode build or --mode all",
        )


def _build_mock_ebi_ftp(root: Path) -> None:
    """Create a realistic local mock EBI MGnify FTP tree with 2 prok catalogues, 1 euk catalogue, and 1 dup catalogue."""
    # 1. human-skin/v1.0 (uncompressed prokaryotic)
    skin = root / "human-skin" / "v1.0"
    skin.mkdir(parents=True, exist_ok=True)
    (skin / "genomes-all_metadata.tsv").write_text(
        "Genome\tSpecies_rep\tLineage\tFTP_download\n"
        "MGYG000511900\tMGYG000514283\td__Bacteria;s__Cutibacterium acnes\tftp://example/all_genomes/MGYG0005119/MGYG000511900/genomes1/MGYG000511900.gff.gz\n"
        "MGYG000514283\tMGYG000514283\td__Bacteria;s__Cutibacterium acnes\tftp://example/all_genomes/MGYG0005142/MGYG000514283/genomes1/MGYG000514283.gff.gz\n",
        encoding="utf-8",
    )
    sg = skin / "species_catalogue" / "MGYG0005142" / "MGYG000514283" / "genome"
    sg.mkdir(parents=True, exist_ok=True)
    (sg / "MGYG000514283.fna").write_text(">c1\nATGAAACCC\n", encoding="utf-8")
    (sg / "MGYG000514283.gff").write_text(
        "##gff-version 3\nc1\tProkka\tCDS\t1\t9\t.\t+\t0\tID=MGYG000514283_00001\n",
        encoding="utf-8",
    )
    (sg / "MGYG000514283_eggNOG.tsv").write_text(
        "#query\tKEGG_ko\nMGYG000514283_00001\tko:K00001\n",
        encoding="utf-8",
    )
    (sg / "MGYG000514283.faa").write_text(">MGYG000514283_00001\nMKP\n", encoding="utf-8")

    # 2. human-oral/v1.0.1 (uncompressed prokaryotic)
    oral = root / "human-oral" / "v1.0.1"
    oral.mkdir(parents=True, exist_ok=True)
    (oral / "genomes-all_metadata.tsv").write_text(
        "Genome\tSpecies_rep\tLineage\tFTP_download\n"
        "MGYG000298013\tMGYG000298013\td__Bacteria;s__Prevotella pallens\tftp://example/all_genomes/MGYG0002980/MGYG000298013/genomes1/MGYG000298013.gff.gz\n",
        encoding="utf-8",
    )
    og = oral / "species_catalogue" / "MGYG0002980" / "MGYG000298013" / "genome"
    og.mkdir(parents=True, exist_ok=True)
    (og / "MGYG000298013.fna").write_text(">o1\nATGGGGTTT\n", encoding="utf-8")
    (og / "MGYG000298013.gff").write_text(
        "##gff-version 3\no1\tProkka\tCDS\t1\t9\t.\t+\t0\tID=MGYG000298013_00001\n",
        encoding="utf-8",
    )
    (og / "MGYG000298013_eggNOG.tsv").write_text(
        "#query\tKEGG_ko\nMGYG000298013_00001\tko:K00002\n",
        encoding="utf-8",
    )
    (og / "MGYG000298013.faa").write_text(">MGYG000298013_00001\nMGF\n", encoding="utf-8")

    # 3. human-skin-eukaryotes/v1.0 (gzipped eukaryotic multi-exon Parent= GFF3)
    euk = root / "human-skin-eukaryotes" / "v1.0"
    euk.mkdir(parents=True, exist_ok=True)
    (euk / "genomes-all_metadata.tsv").write_text(
        "Genome\tSpecies_rep\tBUSCO_quality\tLineage\tFTP_download\n"
        "MGYG000535940\tMGYG000535940\tComplete:90%\td__Eukaryota;s__Malassezia restricta\tftp://example/all_genomes/MGYG0005359/MGYG000535940/genomes1/MGYG000535940.gff.gz\n",
        encoding="utf-8",
    )
    eg = euk / "species_catalogue" / "MGYG0005359" / "MGYG000535940" / "genome"
    eg.mkdir(parents=True, exist_ok=True)
    _write_gz(eg / "MGYG000535940.fna.gz", ">e1\nATGCCCAAA\n")
    _write_gz(
        eg / "MGYG000535940.gff.gz",
        "##gff-version 3\n"
        "e1\tBRAKER\tCDS\t1\t3\t.\t+\t0\tID=MGYG000535940_00001.t1.CDS1;Parent=MGYG000535940_00001.t1\n"
        "e1\tBRAKER\tCDS\t7\t9\t.\t+\t0\tID=MGYG000535940_00001.t1.CDS2;Parent=MGYG000535940_00001.t1\n",
    )
    _write_gz(
        eg / "MGYG000535940_eggNOG.tsv.gz",
        "#query\tKEGG_ko\nMGYG000535940_00001.t1\tko:K00003\n",
    )
    _write_gz(eg / "MGYG000535940.faa.gz", ">MGYG000535940_00001.t1\nMK\n")

    # 4. dup-cat/v1.0 (duplicate genome ID MGYG000514283 for collision test)
    dup = root / "dup-cat" / "v1.0"
    dup.mkdir(parents=True, exist_ok=True)
    (dup / "genomes-all_metadata.tsv").write_text(
        "Genome\tSpecies_rep\tLineage\nMGYG000514283\tMGYG000514283\td__Bacteria\n",
        encoding="utf-8",
    )


def _start_mock_http_server(root: Path) -> tuple[http.server.ThreadingHTTPServer, str, list[str]]:
    requests_log: list[str] = []

    class _Handler(http.server.SimpleHTTPRequestHandler):
        def do_GET(self):
            requests_log.append(self.path)
            super().do_GET()

        def log_message(self, fmt, *args):
            pass

    handler = functools.partial(_Handler, directory=str(root))
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    port = server.server_address[1]
    return server, f"http://127.0.0.1:{port}", requests_log


class MgnifyFetchCliTests(unittest.TestCase):
    def _run_fetch(self, *args: str) -> subprocess.CompletedProcess:
        env = {**os.environ, "PYTHONPATH": str(REPO)}
        return subprocess.run(
            [sys.executable, str(FETCH_SCRIPT), *args],
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
        )

    def _run_ingest(self, *args: str) -> subprocess.CompletedProcess:
        env = {**os.environ, "PYTHONPATH": str(REPO)}
        return subprocess.run(
            [sys.executable, str(INGEST_SCRIPT), *args],
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
        )

    def test_normalize_catalogue_spec_variants_and_rejections(self):
        import importlib.util

        spec = importlib.util.spec_from_file_location("tethys_fetch_mgnify", FETCH_SCRIPT)
        assert spec and spec.loader
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        self.assertEqual(mod.normalize_catalogue_spec("human-skin-v1-0"), "human-skin/v1.0")
        self.assertEqual(mod.normalize_catalogue_spec("human-skin/v1.0"), "human-skin/v1.0")
        self.assertEqual(mod.normalize_catalogue_spec("human-oral-v1-0-1"), "human-oral/v1.0.1")
        self.assertEqual(
            mod.normalize_catalogue_spec("human-skin-eukaryotes-v1-0"), "human-skin-eukaryotes/v1.0"
        )
        self.assertEqual(
            mod.normalize_catalogue_spec(
                "https://www.ebi.ac.uk/metagenomics/genome-catalogues/human-gut-v2-0-2"
            ),
            "human-gut/v2.0.2",
        )
        self.assertEqual(
            mod.normalize_catalogue_spec(
                "https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-skin/v1.0/"
            ),
            "human-skin/v1.0",
        )
        self.assertEqual(
            mod.parse_catalogue_list(["human-skin-v1-0, human-oral/v1.0.1"]),
            ["human-skin/v1.0", "human-oral/v1.0.1"],
        )

        for bad in (
            "",
            "human-skin",
            "../human-skin/v1.0",
            "human skin/v1.0",
            "https://example.org/other/path",
            "https://evil.example/metagenomics/genome-catalogues/human-skin-v1-0",
            "https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-skin/v1.0/extra",
            "https://www.ebi.ac.uk/metagenomics/genome-catalogues/human-skin-v1-0?foo=bar",
        ):
            with self.assertRaises(ValueError, msg=f"Expected rejection for {bad!r}"):
                mod.normalize_catalogue_spec(bad)

        with self.assertRaises(ValueError):
            mod.parse_catalogue_list(["human-skin-v1-0,human-skin/v1.0"])

    def test_fetch_two_prok_and_euk_catalogues_with_cache_and_duplicate_guard(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            ftp_root = tmp / "mock_ftp"
            _build_mock_ebi_ftp(ftp_root)
            server, base_url, req_log = _start_mock_http_server(ftp_root)
            self.addCleanup(server.shutdown)
            self.addCleanup(server.server_close)

            cache = tmp / "cache"
            out1 = tmp / "fetch_two_prok"
            p1 = self._run_fetch(
                "--catalogues", "human-skin-v1-0,human-oral/v1.0.1",
                "--cache_dir", str(cache),
                "--base_url", base_url,
                "-o", str(out1),
            )
            self.assertEqual(p1.returncode, 0, msg=p1.stderr)
            manifest1 = json.loads((out1 / "fetch_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest1["n_genomes"], 2)
            self.assertFalse(any(p.endswith(".faa") for p in req_log))

            ing1 = tmp / "ing1"
            pi1 = self._run_ingest(
                "--mgnify_dir", str(out1 / "catalogues"),
                "--mgnify_metadata", str(out1 / "mgnify_metadata.tsv"),
                "-o", str(ing1),
            )
            self.assertEqual(pi1.returncode, 0, msg=pi1.stderr)
            prov1 = json.loads((ing1 / "mgnify_provenance.json").read_text(encoding="utf-8"))
            self.assertEqual(prov1["catalog_version"], "human-oral/v1.0.1,human-skin/v1.0")
            self.assertEqual(sorted(prov1["genome_ids"]), ["MGYG000298013", "MGYG000514283"])

            # Second fetch: human-skin-v1-0 (already cached!) + human-skin-eukaryotes-v1-0 with --include_faa
            req_log.clear()
            out2 = tmp / "fetch_prok_euk"
            p2 = self._run_fetch(
                "--catalogues", "human-skin-v1-0,human-skin-eukaryotes-v1-0",
                "--cache_dir", str(cache),
                "--base_url", base_url,
                "--include_faa",
                "-o", str(out2),
            )
            self.assertEqual(p2.returncode, 0, msg=p2.stderr)
            # Cached skin metadata, fna, gff, eggNOG must NOT be re-downloaded; only its new .faa + euk files
            self.assertFalse(any("MGYG000514283.fna" in p for p in req_log), req_log)
            self.assertFalse(any("MGYG000514283.gff" in p for p in req_log), req_log)
            self.assertTrue(any("MGYG000514283.faa" in p for p in req_log), req_log)
            self.assertTrue(any("MGYG000535940.fna.gz" in p for p in req_log), req_log)

            ing2 = tmp / "ing2"
            pi2 = self._run_ingest(
                "--mgnify_dir", str(out2 / "catalogues"),
                "--mgnify_metadata", str(out2 / "mgnify_metadata.tsv"),
                "--require_faa",
                "-o", str(ing2),
            )
            self.assertEqual(pi2.returncode, 0, msg=pi2.stderr)
            self.assertIn(">MGYG000535940_00001.t1\nATGAAA\n", (ing2 / "cds" / "MGYG000535940.ffn").read_text(encoding="utf-8"))

            # Duplicate MGYG ID across catalogues must fail fast
            p_dup = self._run_fetch(
                "--catalogues", "human-skin-v1-0,dup-cat-v1-0",
                "--cache_dir", str(cache),
                "--base_url", base_url,
                "-o", str(tmp / "fetch_dup"),
            )
            self.assertNotEqual(p_dup.returncode, 0)
            self.assertIn("Duplicate MGnify species representative", p_dup.stderr)

    def test_fetch_detects_truncated_download_and_repairs_unmarked_cache(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            ftp_root = tmp / "mock_ftp"
            _build_mock_ebi_ftp(ftp_root)

            # 1. Server that advertises full Content-Length but truncates body -> must be rejected
            class _TruncHandler(http.server.BaseHTTPRequestHandler):
                def do_GET(self):
                    rel = self.path.lstrip("/")
                    fpath = ftp_root / rel
                    if not fpath.is_file():
                        self.send_response(404)
                        self.end_headers()
                        return
                    data = fpath.read_bytes()
                    self.send_response(200)
                    self.send_header("Content-Type", "application/octet-stream")
                    if rel.endswith(".gff"):
                        self.send_header("Content-Length", str(len(data)))
                        self.end_headers()
                        self.wfile.write(data[:10])
                    else:
                        self.send_header("Content-Length", str(len(data)))
                        self.end_headers()
                        self.wfile.write(data)

                def log_message(self, fmt, *args):
                    pass

            trunc_srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _TruncHandler)
            threading.Thread(target=trunc_srv.serve_forever, daemon=True).start()
            self.addCleanup(trunc_srv.shutdown)
            self.addCleanup(trunc_srv.server_close)
            trunc_url = f"http://127.0.0.1:{trunc_srv.server_address[1]}"

            p_trunc = self._run_fetch(
                "--catalogues", "human-skin-v1-0",
                "--cache_dir", str(tmp / "cache_trunc"),
                "--base_url", trunc_url,
                "--retries", "1",
                "-o", str(tmp / "out_trunc"),
            )
            self.assertNotEqual(p_trunc.returncode, 0)
            self.assertIn("Truncated download", p_trunc.stderr)

            # 2. Legacy unmarked truncated cached file must be repaired via HEAD Content-Length check
            good_srv, good_url, _ = _start_mock_http_server(ftp_root)
            self.addCleanup(good_srv.shutdown)
            self.addCleanup(good_srv.server_close)

            repair_cache = tmp / "cache_repair"
            stale_gff = (
                repair_cache / "human-skin" / "v1.0" / "species_catalogue"
                / "MGYG0005142" / "MGYG000514283" / "genome" / "MGYG000514283.gff"
            )
            stale_gff.parent.mkdir(parents=True, exist_ok=True)
            stale_gff.write_text("##gff-version 3\n", encoding="utf-8")

            p_rep = self._run_fetch(
                "--catalogues", "human-skin-v1-0",
                "--cache_dir", str(repair_cache),
                "--base_url", good_url,
                "-o", str(tmp / "out_repair"),
            )
            self.assertEqual(p_rep.returncode, 0, msg=p_rep.stderr)
            self.assertIn("Removing truncated cached file MGYG000514283.gff", p_rep.stderr)
            self.assertIn("MGYG000514283_00001", stale_gff.read_text(encoding="utf-8"))

    def test_ingest_tolerates_tiny_ebi_gff_orphan_kos_and_rejects_large_mismatch(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            # 120 CDSs in GFF3 + 121 KO queries in eggNOG (1 orphan <1% -> warn and omit orphan cleanly)
            d_ok = tmp / "ebi_orphan_ok"
            d_ok.mkdir()
            seq = "ATGAAACCC" * 130
            (d_ok / "MGYG900.fna").write_text(f">c1\n{seq}\n", encoding="utf-8")
            gff_lines = ["##gff-version 3"]
            egg_lines = ["#query\tKEGG_ko"]
            for i in range(1, 121):
                s = (i - 1) * 9 + 1
                e = s + 8
                gff_lines.append(f"c1\tProdigal\tCDS\t{s}\t{e}\t.\t+\t0\tID=MGYG900_{i:05d};locus_tag=MGYG900_{i:05d}")
                egg_lines.append(f"MGYG900_{i:05d}\tko:K00001")
            egg_lines.append("MGYG900_99999\tko:K00002")
            (d_ok / "MGYG900.gff").write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
            (d_ok / "MGYG900_eggNOG.tsv").write_text("\n".join(egg_lines) + "\n", encoding="utf-8")

            out_ok = tmp / "out_ok"
            p_ok = self._run_ingest("--mgnify_dir", str(d_ok), "-o", str(out_ok))
            self.assertEqual(p_ok.returncode, 0, msg=p_ok.stderr)
            self.assertIn("omitting unextractable orphan KO rows", p_ok.stderr)
            inv = json.loads((out_ok / "mgnify_inventory.json").read_text(encoding="utf-8"))
            self.assertEqual(inv["genomes"][0]["n_ko_genes"], 120)
            self.assertEqual(inv["genomes"][0]["n_unmapped_ko_genes"], 1)
            with gzip.open(out_ok / "mgnify_annotations.tsv.gz", "rt", encoding="utf-8") as fh:
                ann_text = fh.read()
            self.assertNotIn("MGYG900_99999", ann_text)

            # 10 missing KO queries out of 130 (>1%) -> must still fail fast
            for j in range(1, 11):
                egg_lines.append(f"MGYG900_88{j:03d}\tko:K00003")
            (d_ok / "MGYG900_eggNOG.tsv").write_text("\n".join(egg_lines) + "\n", encoding="utf-8")
            p_fail = self._run_ingest("--mgnify_dir", str(d_ok), "-o", str(tmp / "out_fail"))
            self.assertNotEqual(p_fail.returncode, 0)
            self.assertIn("Could not map all eggNOG KO queries", p_fail.stderr)

    def test_fetch_rejects_hostile_metadata_paths_before_per_genome_io(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            ftp_root = tmp / "mock_ftp"
            cat = ftp_root / "human-skin" / "v1.0"
            cat.mkdir(parents=True)
            server, base_url, req_log = _start_mock_http_server(ftp_root)
            self.addCleanup(server.shutdown)
            self.addCleanup(server.server_close)

            sentinel_cache = tmp / "escape.fna"
            sentinel_cache.write_text("KEEP_ME\n", encoding="utf-8")
            sentinel_out = tmp / "escape_out.fna"
            sentinel_out.write_text("KEEP_OUT\n", encoding="utf-8")

            hostile_tables = [
                "Genome\tSpecies_rep\tLineage\tFTP_download\n../escape\t../escape\td__Bacteria\t\n",
                "Genome\tSpecies_rep\tLineage\tFTP_download\n/tmp/escape\t/tmp/escape\td__Bacteria\t\n",
                (
                    "Genome\tSpecies_rep\tLineage\tFTP_download\n"
                    "MGYG000514283\tMGYG000514283\td__Bacteria\t"
                    "ftp://example/all_genomes/../../evil/MGYG000514283/genomes1/MGYG000514283.gff.gz\n"
                ),
            ]
            for idx_case, table_text in enumerate(hostile_tables):
                req_log.clear()
                (cat / "genomes-all_metadata.tsv").write_text(table_text, encoding="utf-8")
                cache_dir = tmp / f"cache_{idx_case}"
                out_dir = tmp / f"out_{idx_case}"
                proc = self._run_fetch(
                    "--catalogues", "human-skin-v1-0",
                    "--cache_dir", str(cache_dir),
                    "--base_url", base_url,
                    "-o", str(out_dir),
                )
                self.assertNotEqual(proc.returncode, 0, f"Hostile case {idx_case} must fail")
                self.assertEqual(sentinel_cache.read_text(encoding="utf-8"), "KEEP_ME\n")
                self.assertEqual(sentinel_out.read_text(encoding="utf-8"), "KEEP_OUT\n")
                # Only metadata fetch allowed; zero per-genome requests may be issued
                self.assertFalse(
                    any("species_catalogue" in p for p in req_log),
                    f"Unexpected per-genome requests on hostile metadata case {idx_case}: {req_log}",
                )

    def test_fetch_cache_head_unavailable_corruption_origin_html_zlib_and_mixed_metadata(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            ftp_root = tmp / "mock_ftp"
            _build_mock_ebi_ftp(ftp_root)

            # 1) Unmarked 3-byte file when server rejects HEAD (405) -> MUST re-fetch via GET (never certify 3 bytes)
            get_paths: list[str] = []

            class _NoHeadHandler(http.server.SimpleHTTPRequestHandler):
                def do_HEAD(self):
                    self.send_response(405)
                    self.end_headers()

                def do_GET(self):
                    get_paths.append(self.path)
                    super().do_GET()

                def log_message(self, fmt, *args):
                    pass

            nohead_srv = http.server.ThreadingHTTPServer(
                ("127.0.0.1", 0),
                functools.partial(_NoHeadHandler, directory=str(ftp_root)),
            )
            threading.Thread(target=nohead_srv.serve_forever, daemon=True).start()
            self.addCleanup(nohead_srv.shutdown)
            self.addCleanup(nohead_srv.server_close)
            nohead_url = f"http://127.0.0.1:{nohead_srv.server_address[1]}"

            cache_nh = tmp / "cache_nohead"
            cached_gff = (
                cache_nh / "human-skin" / "v1.0" / "species_catalogue"
                / "MGYG0005142" / "MGYG000514283" / "genome" / "MGYG000514283.gff"
            )
            cached_gff.parent.mkdir(parents=True, exist_ok=True)
            cached_gff.write_bytes(b"bad")
            p_nh = self._run_fetch(
                "--catalogues", "human-skin-v1-0",
                "--cache_dir", str(cache_nh),
                "--base_url", nohead_url,
                "-o", str(tmp / "out_nohead"),
            )
            self.assertEqual(p_nh.returncode, 0, msg=p_nh.stderr)
            self.assertIn("MGYG000514283_00001", cached_gff.read_text(encoding="utf-8"))
            self.assertTrue(any(p.endswith("MGYG000514283.gff") for p in get_paths))

            # Clean second run on the same origin must require ZERO GETs
            get_paths.clear()
            p_nh2 = self._run_fetch(
                "--catalogues", "human-skin-v1-0",
                "--cache_dir", str(cache_nh),
                "--base_url", nohead_url,
                "-o", str(tmp / "out_nohead_2"),
            )
            self.assertEqual(p_nh2.returncode, 0, msg=p_nh2.stderr)
            self.assertEqual(get_paths, [], f"Expected zero GETs on clean cached rerun, got {get_paths}")

            # 2) Same-size corruption of a verified cached file -> SHA-256 mismatch detected and re-fetched
            orig_bytes = cached_gff.read_bytes()
            corrupt_bytes = b"X" * len(orig_bytes)
            cached_gff.write_bytes(corrupt_bytes)
            p_corrupt = self._run_fetch(
                "--catalogues", "human-skin-v1-0",
                "--cache_dir", str(cache_nh),
                "--base_url", nohead_url,
                "-o", str(tmp / "out_corrupt_repair"),
            )
            self.assertEqual(p_corrupt.returncode, 0, msg=p_corrupt.stderr)
            self.assertEqual(cached_gff.read_bytes(), orig_bytes)
            self.assertTrue(any(p.endswith("MGYG000514283.gff") for p in get_paths))

            # 3) Changed base_url (unreachable origin) must NOT silently trust cached files from prior origin
            p_origin = self._run_fetch(
                "--catalogues", "human-skin-v1-0",
                "--cache_dir", str(cache_nh),
                "--base_url", "http://127.0.0.1:1",
                "--retries", "1",
                "-o", str(tmp / "out_wrong_origin"),
            )
            self.assertNotEqual(p_origin.returncode, 0)

            # 4) HTML body served as application/octet-stream + corrupt DEFLATE (zlib.error) must be rejected cleanly
            class _BadPayloadHandler(http.server.BaseHTTPRequestHandler):
                mode = "html"

                def do_GET(self):
                    rel = self.path.lstrip("/")
                    fpath = ftp_root / rel
                    if not fpath.is_file():
                        self.send_response(404)
                        self.end_headers()
                        return
                    if rel.endswith(".fna.gz") and self.mode == "zlib":
                        # Valid 10-byte gzip header followed by garbage DEFLATE bytes -> triggers zlib.error
                        payload = b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03\xff\xff\xff\xff\x00\x00"
                    elif rel.endswith(".fna") and self.mode == "html":
                        payload = b"<!DOCTYPE html><html><body>Maintenance</body></html>"
                    else:
                        payload = fpath.read_bytes()
                    self.send_response(200)
                    self.send_header("Content-Type", "application/octet-stream")
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload)

                def log_message(self, fmt, *args):
                    pass

            bad_srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _BadPayloadHandler)
            threading.Thread(target=bad_srv.serve_forever, daemon=True).start()
            self.addCleanup(bad_srv.shutdown)
            self.addCleanup(bad_srv.server_close)
            bad_url = f"http://127.0.0.1:{bad_srv.server_address[1]}"

            _BadPayloadHandler.mode = "html"
            p_html = self._run_fetch(
                "--catalogues", "human-skin-v1-0",
                "--cache_dir", str(tmp / "cache_html"),
                "--base_url", bad_url,
                "--retries", "1",
                "-o", str(tmp / "out_html"),
            )
            self.assertNotEqual(p_html.returncode, 0)
            self.assertIn("HTML", p_html.stderr)

            _BadPayloadHandler.mode = "zlib"
            cache_zlib = tmp / "cache_zlib"
            p_zlib = self._run_fetch(
                "--catalogues", "human-skin-eukaryotes-v1-0",
                "--cache_dir", str(cache_zlib),
                "--base_url", bad_url,
                "--retries", "1",
                "-o", str(tmp / "out_zlib"),
            )
            self.assertNotEqual(p_zlib.returncode, 0)
            self.assertIn("not valid gzip", p_zlib.stderr)
            self.assertEqual(list(cache_zlib.rglob("*.part")), [])

            # 5) Mixed metadata: species A has explicit rep row, species B appears only via member row -> BOTH kept
            import importlib.util

            spec = importlib.util.spec_from_file_location("tethys_fetch_mgnify_meta", FETCH_SCRIPT)
            assert spec and spec.loader
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            mixed_meta = tmp / "mixed_meta.tsv"
            mixed_meta.write_text(
                "Genome\tSpecies_rep\tLineage\tFTP_download\n"
                "MGYG000000001\tMGYG000000001\td__Bacteria;s__A\t\n"
                "MGYG000000099\tMGYG000000002\td__Bacteria;s__B\t\n",
                encoding="utf-8",
            )
            parsed_reps = mod._parse_species_reps(mixed_meta)
            self.assertEqual([r["genome_id"] for r in parsed_reps], ["MGYG000000001", "MGYG000000002"])

    def test_ingest_orphan_ko_strict_one_percent_boundaries(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)

            def _make_bundle(name: str, n_cds: int, n_orphans: int, use_ffn: bool = False) -> Path:
                d = tmp / name
                d.mkdir()
                seq = "ATGAAACCC" * (n_cds + 2)
                (d / "G1.fna").write_text(f">c1\n{seq}\n", encoding="utf-8")
                egg_lines = ["#query\tKEGG_ko"]
                if use_ffn:
                    ffn_lines = []
                    for i in range(1, n_cds + 1):
                        ffn_lines.append(f">G1_{i:05d}\nATGAAACCC")
                        egg_lines.append(f"G1_{i:05d}\tko:K00001")
                    (d / "G1.ffn").write_text("\n".join(ffn_lines) + "\n", encoding="utf-8")
                else:
                    gff_lines = ["##gff-version 3"]
                    for i in range(1, n_cds + 1):
                        s = (i - 1) * 9 + 1
                        gff_lines.append(f"c1\tProdigal\tCDS\t{s}\t{s+8}\t.\t+\t0\tID=G1_{i:05d}")
                        egg_lines.append(f"G1_{i:05d}\tko:K00001")
                    (d / "G1.gff").write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
                for j in range(1, n_orphans + 1):
                    egg_lines.append(f"G1_ORPHAN_{j:03d}\tko:K00002")
                (d / "G1_eggNOG.tsv").write_text("\n".join(egg_lines) + "\n", encoding="utf-8")
                return d

            # 1 / 101 (< 1%) -> accept
            p_101 = self._run_ingest("--mgnify_dir", str(_make_bundle("b_1_101", 100, 1)), "-o", str(tmp / "o_101"))
            self.assertEqual(p_101.returncode, 0, msg=p_101.stderr)

            # 1 / 100 (== 1%), 2 / 100, 5 / 100, 1 / 99, and explicit .ffn 1 / 101 -> ALL rejected
            for label, n_cds, n_orph, use_ffn in (
                ("b_1_100", 99, 1, False),
                ("b_2_100", 98, 2, False),
                ("b_5_100", 95, 5, False),
                ("b_1_99", 98, 1, False),
                ("b_ffn_1_101", 100, 1, True),
            ):
                proc = self._run_ingest(
                    "--mgnify_dir", str(_make_bundle(label, n_cds, n_orph, use_ffn=use_ffn)),
                    "-o", str(tmp / f"o_{label}"),
                )
                self.assertNotEqual(proc.returncode, 0, f"Expected rejection for {label}")

    def test_ingest_gff3_initial_phase_trimming_and_internal_phase_continuity(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            d = tmp / "phase_ok"
            d.mkdir()
            # Contig c1:
            # 1..7   = AATGCCC  (+ strand, phase=1 -> trim 1 leading 'A' -> ATGCCC)
            # 8..15  = GGATGGGG (+ strand, phase=2 -> trim 2 leading 'GG' -> ATGGGG)
            # 16..22 = TTTCATC  (- strand, phase=1 -> revcomp='GATGAAA', trim 1 leading 'G' -> ATGAAA)
            # Multi-exon + strand:
            #   exon1 = 23..27 (len 5) = CATGA, phase=1 -> 4 in-frame bases ATGA (1 base left over -> next phase = 2)
            #   intron = 28..30 = NNN
            #   exon2 = 31..35 (len 5) = AACCC, phase=2 -> spliced CATGAAACCC, trim initial phase 1 -> ATGAAACCC
            (d / "G1.fna").write_text(">c1\nAATGCCCGGATGGGGTTTCATCCATGANNNAACCC\n", encoding="utf-8")
            (d / "G1.gff").write_text(
                "##gff-version 3\n"
                "c1\tBRAKER\tmRNA\t1\t7\t.\t+\t.\tID=tx1\n"
                "c1\tBRAKER\tCDS\t1\t7\t.\t+\t1\tID=tx1.cds1;Parent=tx1\n"
                "c1\tBRAKER\tmRNA\t8\t15\t.\t+\t.\tID=tx2\n"
                "c1\tBRAKER\tCDS\t8\t15\t.\t+\t2\tID=tx2.cds1;Parent=tx2\n"
                "c1\tBRAKER\tmRNA\t16\t22\t.\t-\t.\tID=tx3\n"
                "c1\tBRAKER\tCDS\t16\t22\t.\t-\t1\tID=tx3.cds1;Parent=tx3\n"
                "c1\tBRAKER\tmRNA\t23\t35\t.\t+\t.\tID=tx4\n"
                "c1\tBRAKER\tCDS\t23\t27\t.\t+\t1\tID=tx4.cds1;Parent=tx4\n"
                "c1\tBRAKER\tCDS\t31\t35\t.\t+\t2\tID=tx4.cds2;Parent=tx4\n",
                encoding="utf-8",
            )
            (d / "G1_eggNOG.tsv").write_text(
                "#query\tKEGG_ko\ntx1\tko:K00001\ntx2\tko:K00002\ntx3\tko:K00003\ntx4\tko:K00004\n",
                encoding="utf-8",
            )
            out = tmp / "out_phase"
            p = self._run_ingest("--mgnify_dir", str(d), "-o", str(out))
            self.assertEqual(p.returncode, 0, msg=p.stderr)
            self.assertEqual(
                (out / "cds" / "G1.ffn").read_text(encoding="utf-8"),
                ">tx1\nATGCCC\n>tx2\nATGGGG\n>tx3\nATGAAA\n>tx4\nATGAAACCC\n",
            )

            # Inconsistent internal exon phase (exon2 phase=0 instead of 2) MUST be rejected
            d_bad = tmp / "phase_bad"
            d_bad.mkdir()
            shutil.copy(d / "G1.fna", d_bad / "G1.fna")
            (d_bad / "G1.gff").write_text(
                "##gff-version 3\n"
                "c1\tBRAKER\tmRNA\t23\t35\t.\t+\t.\tID=tx4\n"
                "c1\tBRAKER\tCDS\t23\t27\t.\t+\t1\tID=tx4.cds1;Parent=tx4\n"
                "c1\tBRAKER\tCDS\t31\t35\t.\t+\t0\tID=tx4.cds2;Parent=tx4\n",
                encoding="utf-8",
            )
            (d_bad / "G1_eggNOG.tsv").write_text("#query\tKEGG_ko\ntx4\tko:K00004\n", encoding="utf-8")
            p_bad = self._run_ingest("--mgnify_dir", str(d_bad), "-o", str(tmp / "out_phase_bad"))
            self.assertNotEqual(p_bad.returncode, 0)
            self.assertIn("phase", p_bad.stderr.lower())

    def test_ingest_gff3_shared_parent_namespace_and_complete_bundle_companion_filter(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)

            # 1) Shared non-transcript Parent on two distinct prokaryotic CDSs WITH matching KO IDs -> keep both separate
            d_ko = tmp / "shared_parent_ko"
            d_ko.mkdir()
            (d_ko / "P1.fna").write_text(">c1\nATGAAAATGGGG\n", encoding="utf-8")
            (d_ko / "P1.gff").write_text(
                "##gff-version 3\n"
                "c1\tProkka\tCDS\t1\t6\t.\t+\t0\tID=P1_1;Parent=operon1\n"
                "c1\tProkka\tCDS\t7\t12\t.\t+\t0\tID=P1_2;Parent=operon1\n",
                encoding="utf-8",
            )
            (d_ko / "P1_eggNOG.tsv").write_text(
                "#query\tKEGG_ko\nP1_1\tko:K00001\nP1_2\tko:K00002\n",
                encoding="utf-8",
            )
            o_ko = tmp / "o_shared_ko"
            p_ko = self._run_ingest("--mgnify_dir", str(d_ko), "-o", str(o_ko))
            self.assertEqual(p_ko.returncode, 0, msg=p_ko.stderr)
            self.assertEqual((o_ko / "cds" / "P1.ffn").read_text(encoding="utf-8"), ">P1_1\nATGAAA\n>P1_2\nATGGGG\n")

            # 2) Same shared non-transcript Parent with ZERO KOs -> still keep both separate (never collapse!)
            d_noko = tmp / "shared_parent_noko"
            d_noko.mkdir()
            shutil.copy(d_ko / "P1.fna", d_noko / "P1.fna")
            shutil.copy(d_ko / "P1.gff", d_noko / "P1.gff")
            (d_noko / "P1_eggNOG.tsv").write_text("#query\tKEGG_ko\nP1_1\t-\n", encoding="utf-8")
            o_noko = tmp / "o_shared_noko"
            p_noko = self._run_ingest("--mgnify_dir", str(d_noko), "-o", str(o_noko))
            self.assertEqual(p_noko.returncode, 0, msg=p_noko.stderr)
            self.assertEqual((o_noko / "cds" / "P1.ffn").read_text(encoding="utf-8"), ">P1_1\nATGAAA\n>P1_2\nATGGGG\n")

            # 3) Zero-KO multi-exon transcript WITH mRNA record -> spliced by Parent
            d_euk_noko = tmp / "euk_noko"
            d_euk_noko.mkdir()
            (d_euk_noko / "E1.fna").write_text(">c1\nATGNNNCCC\n", encoding="utf-8")
            (d_euk_noko / "E1.gff").write_text(
                "##gff-version 3\n"
                "c1\tBRAKER\tmRNA\t1\t9\t.\t+\t.\tID=E1_t1\n"
                "c1\tBRAKER\tCDS\t1\t3\t.\t+\t0\tID=E1_t1.cds1;Parent=E1_t1\n"
                "c1\tBRAKER\tCDS\t7\t9\t.\t+\t0\tID=E1_t1.cds2;Parent=E1_t1\n",
                encoding="utf-8",
            )
            (d_euk_noko / "E1_eggNOG.tsv").write_text("#query\tKEGG_ko\nE1_t1\t-\n", encoding="utf-8")
            o_euk = tmp / "o_euk_noko"
            p_euk = self._run_ingest("--mgnify_dir", str(d_euk_noko), "-o", str(o_euk))
            self.assertEqual(p_euk.returncode, 0, msg=p_euk.stderr)
            self.assertEqual((o_euk / "cds" / "E1.ffn").read_text(encoding="utf-8"), ">E1_t1\nATGCCC\n")

            # 4) Zero-KO lone exon with multi-parent Parent=tx1,tx2 and NO mRNA records -> reject cleanly
            d_mp = tmp / "multi_parent_ambig"
            d_mp.mkdir()
            (d_mp / "E2.fna").write_text(">c1\nATGCCC\n", encoding="utf-8")
            (d_mp / "E2.gff").write_text(
                "##gff-version 3\n"
                "c1\tBRAKER\tCDS\t1\t6\t.\t+\t0\tID=E2.cds1;Parent=tx1,tx2\n",
                encoding="utf-8",
            )
            (d_mp / "E2_eggNOG.tsv").write_text("#query\tKEGG_ko\nE2\t-\n", encoding="utf-8")
            p_mp = self._run_ingest("--mgnify_dir", str(d_mp), "-o", str(tmp / "o_mp"))
            self.assertNotEqual(p_mp.returncode, 0)
            self.assertIn("multi-parent", p_mp.stderr.lower())

            # 5) Complete-bundle-first companion filtering: G, my_genes, my_cds, my_metAEuk all survive;
            #    companions G_tRNAs.fasta, G_pan-genome_v1.fna, G_antismash_regions.gff ignored cleanly
            d_comp = tmp / "companions"
            d_comp.mkdir()
            for stem in ("G", "my_genes", "my_cds", "my_metAEuk"):
                (d_comp / f"{stem}.fna").write_text(">c1\nATGAAA\n", encoding="utf-8")
                (d_comp / f"{stem}.gff").write_text(
                    f"##gff-version 3\nc1\tP\tCDS\t1\t6\t.\t+\t0\tID={stem}_1\n",
                    encoding="utf-8",
                )
                (d_comp / f"{stem}_eggNOG.tsv").write_text(
                    f"#query\tKEGG_ko\n{stem}_1\tko:K00001\n",
                    encoding="utf-8",
                )
            for comp in ("G_tRNAs.fasta", "G_pan-genome_v1.fna", "G_antismash_regions.gff", "G_rRNAs.fasta"):
                (d_comp / comp).write_text("ignored companion\n", encoding="utf-8")
            o_comp = tmp / "o_comp"
            p_comp = self._run_ingest("--mgnify_dir", str(d_comp), "-o", str(o_comp))
            self.assertEqual(p_comp.returncode, 0, msg=p_comp.stderr)
            self.assertEqual(
                sorted(p.stem for p in (o_comp / "assemblies").iterdir()),
                ["G", "my_cds", "my_genes", "my_metAEuk"],
            )


if __name__ == "__main__":
    unittest.main()
