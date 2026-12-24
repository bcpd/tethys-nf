# Exact-Protein-Deduplication Benchmark

This directory benchmarks lossless exact protein deduplication during `KOfamScan` annotation:

> On a fixed, redundant microbial genome catalog run on native Linux `x86_64` with `KOfamScan`, `--cluster_proteins true --protein_clustering_mode exact` reduces end-to-end build wall time relative to unclustered annotation while preserving **100% identical** per-gene KO assignments, gene ownership, retained/excluded genome sets, `cds.fasta.gz`, and downstream discrete profiling matrices (`feature_prevalence*`, `pathway` coverage).

*(Scope boundary: this evaluates workflow efficiency and lossless equivalence on the measured catalog, database release, and hardware; it does not claim biological accuracy of KO or pathway inference.)*

## Running via GitHub Actions (No Local Linux Box Needed)

Trigger **Actions → Exact-Dedup Benchmark (`benchmark-exact-dedup.yml`) → Run workflow** on `ubuntu-latest` (`x86_64`). The job builds a deterministic 16-strain conspecific redundant catalog + 500-profile HMMER3 KOfam fixture, executes 3 alternating cold pairs (`unclustered -> exact`, `exact -> unclustered`, `unclustered -> exact`), asserts zero lossless discrepancies, and uploads `benchmark_report.md` and `benchmark_report.json` as workflow artifacts.

## Running Locally on Linux `x86_64`

```bash
python benchmarks/exact_dedup/run_benchmark.py \
  --work_root ./benchmark_out \
  --genomes_dir /path/to/redundant_genomes \
  --samplesheet /path/to/samplesheet.csv \
  --kofam_db /path/to/kofam_db \
  --pathway_db packaged \
  --profile conda,linux \
  --pairs 3 \
  --threads 4 \
  --kofam_cpus 2
```
