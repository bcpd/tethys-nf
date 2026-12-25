# Exact-Protein-Deduplication Benchmark

This directory benchmarks lossless exact protein deduplication during `KOfamScan` annotation:

> On a fixed, redundant microbial genome catalog run on native Linux `x86_64` with `KOfamScan`, `--cluster_proteins true --protein_clustering_mode exact` reduces end-to-end `--mode all` wall time (and summed `KOFAM_SCAN` task time) relative to unclustered annotation while preserving **100% identical** per-gene KO assignments, gene ownership, retained and excluded genome sets (`genomes_excluded.list`), species-cluster genome partitions, `cds.fasta.gz`, and downstream discrete profiling matrices (`feature` prevalence, binary prevalence, prevalence ratio, and `pathway` coverage across genomes and canonicalized species clusters).

*(Scope boundary: this evaluates workflow efficiency and lossless equivalence on the measured synthetic or user-supplied catalog, database release, and hardware; it does not claim biological accuracy of KO or pathway inference.)*

## Running via GitHub Actions (No Local Linux Box Needed)

Trigger **Actions → Exact-Dedup Benchmark (`benchmark-exact-dedup.yml`) → Run workflow** on `ubuntu-latest` (`x86_64`). The job builds a deterministic synthetic fixture (16 conspecific ~59 kb assemblies with ~90% shared exact proteins, 2 synthetic paired-end samples, and a 500-profile HMMER3 KOfam DB containing 4 M00008 target profiles + 496 decoy profiles), executes 3 alternating fresh `--mode all` pairs (`unclustered -> exact`, `exact -> unclustered`, `unclustered -> exact`), canonicalizes species clusters by member genome sets, asserts zero lossless discrepancies, and uploads `benchmark_report.md` and `benchmark_report.json` as workflow artifacts.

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
