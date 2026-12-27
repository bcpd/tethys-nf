# Changelog

All notable changes to `tethys-nf` are documented in this file.

## [1.2.0] — Full-CDS Indexing, Unified Environment & Direct EBI MGnify Catalogues

### Breaking / Semantic Changes
- **Index all predicted CDSs by default (`--index_all_cds true`):**
  - `TETHYS_PREPROCESS` and `TETHYS_INDEX` now index **all** predicted CDSs (both KO-annotated and unannotated CDSs) in `Salmon` by default across custom (`--genomes_dir`), GTDB (`--gtdb_syldb`), and MGnify (`--mgnify_*`) catalogs.
  - Unannotated CDSs act as competing quantifiable CDS targets (not Salmon's `--decoys` background mode), normalize `TPM` across the full coding metagenome instead of KO-annotated CDSs alone, remain available in per-sample `gene_abundances.genomes.*.parquet`, and are skipped cleanly during KO and KEGG pathway aggregation.
  - Genomes with ≥1 predicted CDS (even with 0 KO hits) are retained in `Sylph` and `gene_abundances`; only 0-CDS assemblies are excluded (pathway-enabled builds still require ≥1 overlapping KO across the catalogue).
  - Pass `--index_all_cds false` to restore `v1.1` KO-annotated-only indexing and TPM normalization. `preprocess_metadata.json`, `index/config.json`, and functional `run_provenance.json` record `cds_indexing_mode` (`all_cds` vs `annotated_only`) independently of annotation metadata; `tethys-index.py` validates mode consistency and `tethys-merge.py` rejects invalid, missing (under `--require_provenance` against a mode-aware index), or mismatched modes.

### Improvements & Fixes
- **Single Conda/Micromamba environment (`environment.yml`):** One environment bundles Nextflow and all core build/profiling tools (`micromamba create -y -n tethys-nf -f environment.yml`; add `--platform osx-64` on Apple Silicon) so you can run `nextflow run .` directly without `-profile conda`.
- **Direct EBI MGnify downloads (`--mgnify_catalogues`, `--mgnify_cache_dir`):** Pass any comma-separated list of EBI MGnify catalogue IDs, `<biome>/<version>` paths, or official EBI URLs to download, cache, and combine species representatives automatically, with metadata path confinement inside cache/staging roots and source-URL, `Content-Length`, SHA-256, and gzip EOF verification.
- **Combined prokaryotic + eukaryotic MGnify ingestion (`bin/tethys-ingest-mgnify.py`):** Splices multi-exon eukaryotic GFF3 CDSs using `mRNA`/`transcript` records and KO evidence, validates internal exon phase continuity and trims nonzero 5' initial phase offsets, preserves complete genome bundles before filtering companion siblings, and enforces a strict `<1%` (at `>= 100` KO genes) orphan-KO limit on GFF3 inputs.
- **Custom empty annotations (`tethys/utils.py`, `bin/tethys-preprocess.py`):** Properly normalizes empty collection literals (`set()`, `[]`, `()`) in custom annotation tables so unannotated genes never produce literal `"set()"` features.
- **Documentation (`README.md`):** Reorganized with a 4-example Quickstart, motivation summary, stage-by-stage walkthroughs, and a documented `--mgnify_manifest` table.

## [1.1.0] — EMBL-EBI Pathway Engine, Integrity Hardening & Catalog Scaling

### Breaking Changes
- **Pathway engine migrated from `kegg-pathway-profiler` to EMBL-EBI `kegg-pathways-completeness==1.4.4` (Apache-2.0):**
  - `--pathway_db` now requires an explicit local plain-text EBI `modules_table.tsv` (or directory containing it) or the explicit opt-in token `--pathway_db packaged` (resolving `kegg-pathways-completeness==1.4.4`'s bundled 573-module definitions). Binary/gzip/pickle pathway files (`database.pkl.gz`) are rejected on non-`awsbatch` runs, and implicit online KEGG REST downloads have been removed.
  - Module coverage uses EBI's 573-module definitions (vs. 482 in legacy `KEGG_v2024.8.22`), normalized from EBI's `0–100` (2-decimal) percentage to `[0.0, 1.0]`. Multi-subunit complexes (`+`) receive proportional subunit credit (`1/k` per subunit), while optional subunits (`-Kxxxxx`) and unknown-step placeholders (`--`) carry weight `0`. Nested module references are not recursively evaluated: with KO-only inputs, 6 wholly nested super-modules (`M00611`–`M00614`, `M00617`–`M00618`) score `0`, 2 mixed definitions (`M00615`, `M00616`) cap at `0.5`, and `M01062` caps at `0.75` due to an upstream trailing-space parsing quirk in packaged EBI `1.4.4` (see [README.md](README.md#3-profile-samples---mode-profile)).
  - Pathway DAGs are rebuilt in-memory directly from plain-text `modules_table.tsv` (zero `pickle.load()` of `graphs.pkl` in the local EBI engine) and evaluated with a topological DAG dynamic program (`O(V + E)` for constant-total-weight DAGs such as all 573 packaged EBI 1.4.4 definitions, with a state-tracking fallback for custom graphs having unequal path weights). Duplicate header columns, duplicate module IDs, and leading/trailing whitespace in module IDs are rejected before graph construction.
  - Analytical semantics explicitly documented in [README.md](README.md#3-profile-samples---mode-profile): `Sylph` (whole-genome assemblies) and `Salmon` (KO-annotated CDSs) profile independently; aggregate KO presence uses the legacy `> 0` estimated-reads threshold (`threshold=0`); and module abundances sum all associated KOs (including shared, optional, and alternative KOs), so module abundances are non-additive across modules and do not represent metabolic activity or flux.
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
  - Canonicalized `md5hashes.json` to emit POSIX index-relative keys for scientific index artifacts (`config.json`, `database/*` including `gene_to_data.pkl.gz`, `genome_to_data.pkl.gz`, `genomes.syldb`, and `modules_table.tsv`, and all `salmon_index/*` files, excluding `md5hashes.json` itself and mutable `logs/` and `tmp/`), added unambiguous legacy prefixed-key normalization, required verified MD5 entries across the full set of consumed scientific artifacts in both Nextflow preflight and Python profiling helpers, rejected manifest-free indexes by default (preserving legacy manifest-free compatibility only via explicit standalone `--allow_unverified_legacy_index`), and forwarded `--index_manifest_sha256` from Nextflow into both profiling helpers.
  - Hardened `bin/tethys-index.py --update_with_genomes` to verify existing scientific index integrity before deserializing pickles, enforce genome-set equality against the existing index, stage updated sketch, metadata, config, replacement `md5hashes.json`, and execution logs together outside live index files, and publish through a backup-and-rollback transaction so failures during Sylph execution, file replacement, or manifest publication restore the original consistent index.
  - Added `--pathway_db_sha256` and `--index_manifest_sha256` preflight verification, plus explicit preflight checks for `--threads >= 1` and `--kofam_cpus >= 0`.
- **Cross-branch merge integrity & per-file atomic publication (`bin/tethys-merge.py`, `tethys/utils.py`, `modules/profile_{tax,func}.nf`, `modules/merge_artifacts.nf`):**
  - Enforces exact sample-set equality between `tax` and `func` branches, rejects duplicate normalized sample IDs (e.g., `A` and `sample=A`), emits per-sample `run_provenance.json` during local Nextflow profiling (failing rather than silently omitting provenance if `md5hashes.json` is missing), enforces `--require_provenance` and `--expected_samples` during local Nextflow `--mode all` and `--mode profile` runs (and `--require_provenance` during `--mode merge` when `--index_manifest_sha256` is supplied), requires explicit 64-hex `index_sha256`, non-empty `detection_policy`, and an existing matching index `md5hashes.json` under `--require_provenance`, preserves case-sensitive equality for opaque legacy `index_id` strings while normalizing validated 64-hex digests, and stages each NetCDF file in a temporary directory before per-file atomic `os.replace`.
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
