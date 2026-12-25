# Changelog

All notable changes to `tethys-nf` are documented in this file.

## [Unreleased] (1.1.0-dev)

### Breaking Changes
- **Pathway engine migrated from `kegg-pathway-profiler` to EMBL-EBI `kegg-pathways-completeness==1.4.4` (Apache-2.0):**
  - `--pathway_db` now requires an explicit local plain-text EBI `modules_table.tsv` (or directory containing it) or the explicit opt-in token `--pathway_db packaged` (resolving `kegg-pathways-completeness==1.4.4`'s bundled 573-module definitions). Binary/gzip/pickle pathway files (`database.pkl.gz`) are rejected on non-`awsbatch` runs, and implicit online KEGG REST downloads have been removed.
  - Module coverage uses EBI's 573-module definitions (vs. 482 in legacy `KEGG_v2024.8.22`), normalized from EBI's `0–100` (2-decimal) percentage to `[0.0, 1.0]`. Multi-subunit complexes (`+`) receive proportional subunit credit (`1/k` per subunit), while optional subunits (`-Kxxxxx`) and unknown-step placeholders (`--`) carry weight `0`.
  - Pathway DAGs are rebuilt in-memory directly from plain-text `modules_table.tsv` (zero `pickle.load()` of `graphs.pkl` in the local EBI engine) and evaluated with a topological DAG dynamic program (`O(V + E)` for constant-total-weight DAGs such as all 573 packaged EBI 1.4.4 definitions, with a state-tracking fallback for custom graphs having unequal path weights). Duplicate header columns, duplicate module IDs, and leading/trailing whitespace in module IDs are rejected before graph construction.
  - Indexes record `pathway_engine`, `pathway_engine_version`, `pathway_db_source`, `pathway_db_sha256`, and `number_of_modules` in `index/config.json`; `bin/tethys-profile-pathway.py` rejects legacy `v1.0.0` `pathway_to_data.pkl.gz`-only indexes with an explicit error instead of silently mixing schemas.
- **Salmon alignment output is now opt-in (`--salmon_include_mappings false` by default):**
  - Eliminates wasted uncompressed SAM scratch in `work/` during standard local runs.
  - Passing `--salmon_include_mappings true` (with `--salmon_alignment_format sam|bam|sorted.bam`) retains and publishes `mapped.<fmt>` into `${outdir}/profile/func/<sample_id>/output/` for downstream ambiguity-aware analysis.
  - `bin/tethys-profile-pathway.py` no longer requires `samtools` unless `--salmon_include_mappings` is enabled with `bam` or `sorted.bam`, and runs `salmon quant` and `samtools` as separately checked subprocesses (no shell pipe masking).
- **Prevalence dtype and missingness contract (`int8` → `int32` + `_FillValue = -1`):**
  - `feature_prevalence` is stored as range-validated signed `int32` (preventing `>127` cluster-size wraparound), and `feature_prevalence-binary` is validated strictly to `{0, 1}`.
  - When standalone `bin/tethys-merge.py` is run without `--fillna_with_zeros` (`-z`), missing cells from outer-aligned disjoint samples are encoded with CF `_FillValue = -1` (decoding to `NaN` via `xarray.open_dataset(..., mask_and_scale=True)` and raw `-1` with `mask_and_scale=False`) instead of silently turning `NaN` into `0`.

### Security & Correctness Fixes
- **Index integrity & safe input parsing (`tethys/index.py`, `bin/tethys-index.py`, `bin/tethys-profile-{pathway,taxonomy}.py`, `main.nf`):**
  - Replaced all four `eval()` calls on `feature_mapping.tsv.gz` with a type-validated `ast.literal_eval()` parser (`parse_feature_collection()`).
  - Canonicalized `md5hashes.json` to emit POSIX index-relative keys (excluding `md5hashes.json` itself), added unambiguous legacy prefixed-key normalization, required verified MD5 entries for all deserialized index artifacts (`config.json`, `database/{gene,genome}_to_data.pkl.gz`, and `database/modules_table.tsv` when pathways are enabled), and forwarded `--index_manifest_sha256` from Nextflow into both profiling helpers.
  - Hardened `bin/tethys-index.py --update_with_genomes` to verify existing index integrity before deserializing pickles, enforce genome-set equality against the existing index, and stage Sylph sketch updates atomically so a failed update never corrupts the existing index.
  - Added `--pathway_db_sha256` and `--index_manifest_sha256` preflight verification, plus explicit preflight checks for `--threads >= 1` and `--kofam_cpus >= 0`.
- **Cross-branch merge integrity & per-file atomic publication (`bin/tethys-merge.py`, `tethys/utils.py`, `modules/profile_{tax,func}.nf`):**
  - Enforces exact sample-set equality between `tax` and `func` branches, rejects duplicate normalized sample IDs (e.g., `A` and `sample=A`), emits per-sample `run_provenance.json` during Nextflow profiling, supports `--expected_samples` and strict `--require_provenance` (requiring a 64-hex `index_sha256` and non-empty `detection_policy`), and stages each NetCDF file in a temporary directory before per-file atomic `os.replace`.
- **Empty-result handling:**
  - Successful all-zero Salmon `quant.sf` outputs, positive KOs with zero matched KEGG pathways, and header-only/empty Sylph profiles now emit properly typed empty Parquet tables and merge cleanly across mixed and all-empty cohorts while preserving all `samples` coordinates.
- **CLI & subprocess safety:**
  - Fixed `--update_with_genomes` in `bin/tethys-index.py` (missing `logger`, inverted guards).
  - Read `quant.sf` with `dtype={"Name": str}, keep_default_na=False` to preserve numeric and `"NA"`/`"nan"` gene IDs.
  - Replaced the `sylph profile ... | gzip` shell pipeline in `tethys/profile_taxonomy.py` and the `salmon ... | samtools` shell pipeline in `tethys/profile_pathway.py` with checked subprocess execution followed by Python compression / checked `samtools` conversion so upstream non-zero exits are never masked; forwarded `sylph_sketch_options`; fixed the taxonomy completion log message.
- **Merge memory control & telemetry:**
  - `bin/tethys-merge.py` now writes each NetCDF group once (`mode="w"`), logs merged axis dimensions and estimated uncompressed dense bytes, and releases each `xr.Dataset` immediately.

### Verification & CI
- Added regression suites covering merge/index integrity (`tests/test_merge_and_index_integrity.py`), EMBL-EBI pathway scoring & edge cases (`tests/test_ebi_pathway.py`), prevalence dtype/missingness, empty-result & CLI safety (`tests/test_profiling_correctness.py`), opt-in Salmon mappings & subprocess failure propagation (`tests/test_salmon_mappings.py`), and canonicalized benchmark cluster comparison & CPU preflight (`tests/test_benchmark_comparator.py`).
- Updated GitHub Actions (`ubuntu-latest`, native Linux `x86_64`) CI to run the offline unit/workflow test suite plus a clean-environment real-binary Micromamba end-to-end smoke test (verifying per-sample taxonomic signal and `M00008` pathway completeness), and added a manual-trigger (`workflow_dispatch`) synthetic exact-protein-deduplication benchmark workflow.

## [1.0.0] — Initial AWS-Validated Baseline
- End-to-end Nextflow DSL2 genome-resolved taxonomic (`Sylph`) and functional (`KOfamScan` + `Salmon` + `kegg-pathway-profiler`) profiling with local Conda/Docker and AWS Batch (`-profile awsbatch`) support.
