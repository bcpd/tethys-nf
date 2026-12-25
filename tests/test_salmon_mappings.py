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

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

CORE_DEPS = ("pandas", "pyarrow", "pyexeggutor", "kegg_pathways_completeness")


def _md5_file(path: Path) -> str:
    h = hashlib.md5()
    h.update(path.read_bytes())
    return h.hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


@unittest.skipUnless(all(find_spec(dep) for dep in CORE_DEPS), "Core profile deps required")
class TestSalmonMappings(unittest.TestCase):
    def test_profile_pathway_cli_does_not_require_samtools_when_mappings_disabled_or_sam(self):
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

            gene_to_data = {"g1": {"features": {"K00036"}, "id_genome": "G1", "id_genome_cluster": None}}
            genome_to_data = {"G1": {"id_genome_cluster": None}}
            with gzip.open(idx / "database" / "gene_to_data.pkl.gz", "wb") as fh:
                pickle.dump(gene_to_data, fh)
            with gzip.open(idx / "database" / "genome_to_data.pkl.gz", "wb") as fh:
                pickle.dump(genome_to_data, fh)
            dst_tsv = idx / "database" / "modules_table.tsv"
            shutil.copy(get_packaged_modules_table_path(), dst_tsv)
            (idx / "config.json").write_text(
                json.dumps({
                    "contains_pathways": True,
                    "contains_genome_cluster_mapping": False,
                    "pathway_engine": EBI_ENGINE_NAME,
                    "pathway_engine_version": get_ebi_engine_version(),
                    "pathway_db_source": "packaged",
                    "pathway_db_sha256": _sha256_file(dst_tsv),
                }),
                encoding="utf-8",
            )
            (idx / "md5hashes.json").write_text(
                json.dumps({
                    "config.json": _md5_file(idx / "config.json"),
                    "database/gene_to_data.pkl.gz": _md5_file(idx / "database" / "gene_to_data.pkl.gz"),
                    "database/genome_to_data.pkl.gz": _md5_file(idx / "database" / "genome_to_data.pkl.gz"),
                    "database/modules_table.tsv": _md5_file(dst_tsv),
                }),
                encoding="utf-8",
            )

            r1 = tmp / "s_R1.fastq"
            r2 = tmp / "s_R2.fastq"
            r1.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
            r2.write_text("@r2\nACGT\n+\nIIII\n", encoding="utf-8")

            fake_salmon = tmp / "fake_salmon"
            fake_salmon.write_text(
                "#!/bin/sh\n"
                "outdir=''\n"
                "write_map=0\n"
                "while [ $# -gt 0 ]; do\n"
                "  if [ \"$1\" = '--output' ]; then outdir=\"$2\"; shift 2; continue; fi\n"
                "  if [ \"$1\" = '--writeMappings' ]; then write_map=1; shift; continue; fi\n"
                "  shift\n"
                "done\n"
                "mkdir -p \"$outdir/aux_info\"\n"
                "touch \"$outdir/aux_info/unmapped_names.txt\"\n"
                "printf 'Name\\tLength\\tEffectiveLength\\tTPM\\tNumReads\\ng1\\t1000\\t800\\t100.0\\t5.0\\n' > \"$outdir/quant.sf\"\n"
                "if [ \"$write_map\" -eq 1 ]; then printf '@HD\\tVN:1.0\\n'; fi\n",
                encoding="utf-8",
            )
            fake_salmon.chmod(0o755)

            # Strip PATH to /usr/bin:/bin (no samtools)
            stripped_env = {"PATH": "/usr/bin:/bin", "PYTHONPATH": str(REPO), "HOME": str(tmp)}

            # 1) Default (no --salmon_include_mappings): succeeds without samtools and writes no mapped.sam
            out_off = tmp / "out_off"
            res_off = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "s1",
                    "-d", str(idx), "-o", str(out_off),
                    "--salmon_executable", str(fake_salmon),
                ],
                env=stripped_env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60,
            )
            self.assertEqual(res_off.returncode, 0, res_off.stdout)
            self.assertFalse((out_off / "s1" / "intermediate" / "mapped.sam").exists())

            # 2) Opt-in SAM: succeeds without samtools and writes mapped.sam
            out_sam = tmp / "out_sam"
            res_sam = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "s1",
                    "-d", str(idx), "-o", str(out_sam),
                    "--salmon_executable", str(fake_salmon),
                    "--salmon_include_mappings", "--alignment_format", "sam",
                ],
                env=stripped_env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60,
            )
            self.assertEqual(res_sam.returncode, 0, res_sam.stdout)
            self.assertTrue((out_sam / "s1" / "intermediate" / "mapped.sam").is_file())
            self.assertIn("@HD", (out_sam / "s1" / "intermediate" / "mapped.sam").read_text(encoding="utf-8"))

            # 3) Opt-in BAM without samtools fails explicitly
            res_bam = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "s1",
                    "-d", str(idx), "-o", str(tmp / "out_bam"),
                    "--salmon_executable", str(fake_salmon),
                    "--salmon_include_mappings", "--alignment_format", "bam",
                ],
                env=stripped_env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_bam.returncode, 0, res_bam.stdout)
            self.assertIn("samtools executable not found", res_bam.stdout)

            # 4) Failing Salmon under BAM and sorted.bam MUST fail (no pipe masking, even with pre-existing files)
            failing_salmon = tmp / "failing_salmon"
            failing_salmon.write_text(
                "#!/bin/sh\n"
                "echo 'salmon crashed' >&2\n"
                "exit 17\n",
                encoding="utf-8",
            )
            failing_salmon.chmod(0o755)
            fake_samtools_ok = tmp / "fake_samtools_ok"
            fake_samtools_ok.write_text(
                "#!/bin/sh\n"
                "out=''\n"
                "while [ $# -gt 0 ]; do\n"
                "  if [ \"$1\" = '-o' ]; then out=\"$2\"; shift 2; continue; fi\n"
                "  shift\n"
                "done\n"
                "printf 'BAMDATA' > \"$out\"\n",
                encoding="utf-8",
            )
            fake_samtools_ok.chmod(0o755)
            for fmt in ("bam", "sorted.bam"):
                fail_out = tmp / f"fail_salmon_{fmt.replace('.', '_')}"
                inter = fail_out / "s1" / "intermediate"
                inter.mkdir(parents=True)
                (inter / "quant.sf").write_text("Name\tLength\tEffectiveLength\tTPM\tNumReads\ng1\t100\t80\t1\t1\n", encoding="utf-8")
                (inter / f"mapped.{fmt}").write_bytes(b"PREEXISTING")
                res_fail = subprocess.run(
                    [
                        sys.executable, str(REPO / "bin" / "tethys-profile-pathway.py"),
                        "-1", str(r1), "-2", str(r2), "-n", "s1",
                        "-d", str(idx), "-o", str(fail_out),
                        "--salmon_executable", str(failing_salmon),
                        "--samtools_executable", str(fake_samtools_ok),
                        "--salmon_include_mappings", "--alignment_format", fmt,
                    ],
                    env=stripped_env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
                )
                self.assertNotEqual(res_fail.returncode, 0, f"Failing salmon under {fmt} must fail:\n{res_fail.stdout}")

            # 5) Failing samtools under BAM must fail non-zero
            failing_samtools = tmp / "failing_samtools"
            failing_samtools.write_text("#!/bin/sh\necho 'samtools failed' >&2\nexit 9\n", encoding="utf-8")
            failing_samtools.chmod(0o755)
            res_samtools_fail = subprocess.run(
                [
                    sys.executable, str(REPO / "bin" / "tethys-profile-pathway.py"),
                    "-1", str(r1), "-2", str(r2), "-n", "s1",
                    "-d", str(idx), "-o", str(tmp / "fail_samtools"),
                    "--salmon_executable", str(fake_salmon),
                    "--samtools_executable", str(failing_samtools),
                    "--salmon_include_mappings", "--alignment_format", "bam",
                ],
                env=stripped_env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
            )
            self.assertNotEqual(res_samtools_fail.returncode, 0, res_samtools_fail.stdout)

    @unittest.skipUnless(shutil.which("nextflow"), "Nextflow required for profile_func mapping tests")
    def test_profile_func_default_omits_sam_and_opt_in_publishes_mapping(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir).resolve()
            shutil.copy(REPO / "main.nf", root)
            shutil.copytree(REPO / "modules", root / "modules")
            (root / "nextflow.config").write_text("process.cpus = 1\n", encoding="utf-8")

            scripts = root / "bin"
            scripts.mkdir()
            (scripts / "python").write_text(f'#!/bin/sh\nexec "{sys.executable}" "$@"\n', encoding="utf-8")
            (scripts / "python").chmod(0o755)
            (scripts / "tethys-profile-taxonomy.py").write_text(
                "import argparse\nfrom pathlib import Path\n"
                "p = argparse.ArgumentParser(); p.add_argument('-n'); p.add_argument('-o', type=Path)\n"
                "a, _ = p.parse_known_args()\n"
                "out = a.o / a.n / 'output'; out.mkdir(parents=True)\n"
                "(out / 'table.tsv').write_text('tax\\n')\n",
                encoding="utf-8",
            )
            (scripts / "tethys-profile-pathway.py").write_text(
                "import argparse, json\nfrom pathlib import Path\n"
                "p = argparse.ArgumentParser()\n"
                "p.add_argument('-n'); p.add_argument('-o', type=Path)\n"
                "p.add_argument('--salmon_include_mappings', action='store_true')\n"
                "p.add_argument('--alignment_format', default='sorted.bam')\n"
                "a, _ = p.parse_known_args()\n"
                "out = a.o / a.n / 'output'; out.mkdir(parents=True)\n"
                "inter = a.o / a.n / 'intermediate'; inter.mkdir(parents=True)\n"
                "(out / 'flags.json').write_text(json.dumps({'include': a.salmon_include_mappings, 'fmt': a.alignment_format}))\n"
                "(out / 'table.tsv').write_text('func\\n')\n"
                "if a.salmon_include_mappings:\n"
                "    (inter / f'mapped.{a.alignment_format}').write_text('@HD\\tVN:1.0\\n')\n",
                encoding="utf-8",
            )
            (scripts / "tethys-merge.py").write_text(
                "import argparse\nfrom pathlib import Path\n"
                "p = argparse.ArgumentParser(); p.add_argument('--output_directory', type=Path)\n"
                "a, _ = p.parse_known_args()\n"
                "(a.output_directory / 'merged.nc').write_text('ok\\n')\n",
                encoding="utf-8",
            )

            idx = root / "idx"
            idx.mkdir()
            (idx / "config.json").write_text("{}", encoding="utf-8")
            (root / "r1.fq").write_text("forward", encoding="utf-8")
            (root / "r2.fq").write_text("reverse", encoding="utf-8")
            sheet = root / "samplesheet.csv"
            sheet.write_text("sample_id,fastq_1,fastq_2\ns1,r1.fq,r2.fq\n", encoding="utf-8")

            env = {**os.environ, "NXF_OFFLINE": "true", "NXF_DISABLE_CHECK_LATEST": "true"}

            # 1) Default (salmon_include_mappings=false): no SAM generated or published
            res_default = subprocess.run(
                [
                    "nextflow", "run", "main.nf", "-ansi-log", "false",
                    "--mode", "profile", "--samplesheet", str(sheet),
                    "--index_dir", str(idx), "--outdir", "res_default",
                ],
                cwd=root, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120,
            )
            self.assertEqual(res_default.returncode, 0, res_default.stdout)
            out_def = root / "res_default" / "profile" / "func" / "s1" / "output"
            flags_def = json.loads((out_def / "flags.json").read_text(encoding="utf-8"))
            self.assertFalse(flags_def["include"])
            self.assertFalse((out_def / "mapped.sam").exists())

            # 2) Opt-in (--salmon_include_mappings true): mapped.sam is published
            res_opt = subprocess.run(
                [
                    "nextflow", "run", "main.nf", "-ansi-log", "false",
                    "--mode", "profile", "--samplesheet", str(sheet),
                    "--index_dir", str(idx), "--outdir", "res_opt",
                    "--salmon_include_mappings", "true",
                    "--salmon_alignment_format", "sam",
                ],
                cwd=root, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120,
            )
            self.assertEqual(res_opt.returncode, 0, res_opt.stdout)
            out_opt = root / "res_opt" / "profile" / "func" / "s1" / "output"
            flags_opt = json.loads((out_opt / "flags.json").read_text(encoding="utf-8"))
            self.assertTrue(flags_opt["include"])
            self.assertEqual(flags_opt["fmt"], "sam")
            self.assertTrue((out_opt / "mapped.sam").is_file())
            self.assertIn("@HD", (out_opt / "mapped.sam").read_text(encoding="utf-8"))

            # 3) Invalid alignment format fails at preflight
            res_bad = subprocess.run(
                [
                    "nextflow", "run", "main.nf", "-ansi-log", "false",
                    "--mode", "profile", "--samplesheet", str(sheet),
                    "--index_dir", str(idx), "--outdir", "res_bad",
                    "--salmon_alignment_format", "cram",
                ],
                cwd=root, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120,
            )
            self.assertNotEqual(res_bad.returncode, 0, res_bad.stdout)
            self.assertIn("Unsupported --salmon_alignment_format", res_bad.stdout)


if __name__ == "__main__":
    unittest.main()
