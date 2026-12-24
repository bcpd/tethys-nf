# Changelog

All notable changes to `tethys-nf` are documented in this file.

## [1.1.0] — Unreleased

### Breaking Changes
- **Pathway engine migrated from `kegg-pathway-profiler` to EMBL-EBI `kegg-pathways-completeness==1.4.4` (Apache-2.0):**
  - `--pathway_db` now requires an explicit local plain-text EBI `modules_table.tsv` (or directory containing it) or the explicit opt-in token `--pathway_db packaged` (resolving `kegg-pathways-completeness==1.4.4`'s bundled 573-module definitions). Binary/gzip/pickle pathway files (`database.pkl.gz`) are rejected on non-`awsbatch` runs, and implicit online KEGG REST downloads have been removed.
  - Module coverage uses EBI's 573-module definitions (vs. 482 in legacy `KEGG_v2024.8.22`), normalized from EBI's `0–100` (2-decimal) percentage to `[0.0, 1.0]`. Multi-subunit complexes (`+`) receive proportional subunit credit (`1/k` per subunit), while optional subunits (`-Kxxxxx`) and unknown-step placeholders (`--`) carry weight `0`.
  - Pathway DAGs are rebuilt in-memory directly from plain-text `modules_table.tsv` (zero `pickle.load()` of `graphs.pkl`) and evaluated with exact `O(V + E)` topological DAG dynamic programming (~9,000× faster than unmodified `give_completeness -m` on 1,000-genome catalogs).
  - Indexes record `pathway_engine`, `pathway_engine_version`, `pathway_db_source`, `pathway_db_sha256`, and `number_of_modules` in `index/config.json`; `bin/tethys-profile-pathway.py` rejects legacy `v1.0.0` `pathway_to_data.pkl.gz`-only indexes with an explicit error instead of silently mixing schemas.
- **Salmon alignment output is now opt-in (`--salmon_include_mappings false` by default):**
  - Eliminates wasted uncompressed SAM scratch in `work/` during standard runs.
  - Passing `--salmon_include_mappings true` (with `--salmon_alignment_format sam|bam|sorted.bam`) retains and publishes `mapped.<fmt>` into `${outdir}/profile/func/<sample_id>/output/` for downstream ambiguity-aware analysis.
  - `bin/tethys-profile-pathway.py` no longer requires `samtools` unless `--salmon_include_mappings` is enabled with `bam` or `sorted.bam`.
- **Prevalence dtype and missingness contract (`int8` → `int32` + `_FillValue = -1`):**
  - `feature_prevalence` is stored as range-validated signed `int32` (preventing `>127` cluster-size wraparound), and `feature_prevalence-binary` is validated strictly to `{0, 1}`.
  - When `--fillna_with_zeros` (`-z`) is omitted, missing cells from outer-aligned disjoint samples are encoded with CF `_FillValue = -1` (decoding to `NaN` via `xarray.open_dataset(..., mask_and_scale=True)` and raw `-1` with `mask_and_scale=False`) instead of silently turning `NaN` into `0`.

### Security & Correctness Fixes
- **Cross-branch merge integrity & atomic publication (`bin/tethys-merge.py`, `tethys/utils.py`):**
  - Enforces exact sample-set equality between `tax` and `func` branches, rejects duplicate normalized sample IDs (e.g., `A` and `sample=A`), supports `--expected_samples` and `--require_provenance` (verifying cross-sample index and detection policy), and stages NetCDF files in a temporary directory before atomic `os.replace`.
- **Safe input parsing & digest verification (`tethys/index.py`, `bin/tethys-index.py`, `bin/tethys-profile-{pathway,taxonomy}.py`, `main.nf`):**
  - Replaced all four `eval()` calls on `feature_mapping.tsv.gz` with a bounded `ast.literal_eval()` parser (`parse_feature_collection()`).
  - Added `--pathway_db_sha256` and `--index_manifest_sha256` with upfront SHA-256 / `md5hashes.json` verification before deserializing index pickles.
- **Empty-result handling:**
  - Zero-mapped-read samples, positive KOs with zero matched KEGG pathways, and header-only/empty Sylph profiles now emit properly typed empty Parquet tables and merge cleanly across mixed and all-empty cohorts while preserving all `samples` coordinates.
- **CLI & subprocess safety:**
  - Fixed `--update_with_genomes` in `bin/tethys-index.py` (missing `logger`, inverted guards).
  - Read `quant.sf` with `dtype={"Name": str}, keep_default_na=False` to preserve numeric and `"NA"`/`"nan"` gene IDs.
  - Replaced the `sylph profile ... | gzip` shell pipeline in `tethys/profile_taxonomy.py` with checked execution followed by Python gzip compression so non-zero `sylph` exits are never masked; forwarded `sylph_sketch_options`; fixed the taxonomy completion log message.
- **Merge memory control & telemetry:**
  - `bin/tethys-merge.py` now writes each NetCDF group once (`mode="w"`), logs merged axis dimensions and estimated uncompressed dense bytes, and releases each `xr.Dataset` immediately.

### Verification & CI
- Added regression suites covering merge/index integrity (`tests/test_merge_and_index_integrity.py`), EMBL-EBI pathway scoring (`tests/test_ebi_pathway.py`), prevalence dtype/missingness, empty-result & CLI safety (`tests/test_profiling_correctness.py`), and opt-in Salmon mappings (`tests/test_salmon_mappings.py`).
- Updated GitHub Actions (`ubuntu-latest`) CI to run the full unit/workflow suite plus a clean-environment real-binary end-to-end smoke test and a manual-trigger exact-protein-deduplication benchmark workflow.

## [1.0.0] — Initial AWS-Validated Baseline
- End-to-end Nextflow DSL2 genome-resolved taxonomic (`Sylph`) and functional (`KOfamScan` + `Salmon` + `kegg-pathway-profiler`) profiling with local Conda/Docker and AWS Batch (`-profile awsbatch`) support.
