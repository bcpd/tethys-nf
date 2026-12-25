# tethys-nf

`tethys-nf` is a Nextflow DSL2 pipeline for **custom, genome-resolved taxonomic and functional profiling** of paired-end short-read metagenomes.

Given a set of reference microbial genomes—isolate assemblies, study metagenome-assembled genomes (MAGs), pre-annotated EBI MGnify genomes, or genomes selected from the Genome Taxonomy Database (GTDB) using your reads—`tethys-nf` builds a unified taxonomic and functional index. It then estimates **taxonomic and sequence abundances** alongside **gene abundances** (per genome), **KEGG Ortholog (KO) abundances and detection**, and **KEGG metabolic pathway abundances and coverages** for each sample—resolved at the individual-genome level and (for taxonomic, KO, and pathway profiles) at the species-cluster level.

---

## Why `tethys-nf`?

`tethys-nf` is a Nextflow DSL2 implementation of custom genome-resolved metagenomic profiling, adapted in part from [Leviathan](https://github.com/jolespin/leviathan/tree/ecb9f2c) (commit `ecb9f2c`, July 21, 2025, Apache-2.0).

Its intended use is to build a reusable index from user-selected microbial genomes and produce paired taxonomic and functional profiles with consistent genome and species-cluster identifiers:
- **Custom genome-resolved indexes:** Build indexes from local assemblies (`--genomes_dir`), with experimental options for pre-annotated EBI MGnify genomes (`--mgnify_manifest` / `--mgnify_dir`) and read-guided GTDB genomes (`--gtdb_syldb`). Only coding sequences (CDSs) with matched KO calls enter the Salmon index, and only genomes retaining at least one KO-annotated CDS enter the Sylph index (an all-negative catalog with zero KO hits fails before writing `genomes_excluded.list`).
- **Species clusters without discarding pangenome CDSs:** `Skani` clusters closely related (*conspecific*) genomes into connected components (`PSLC-00001`, `PSLC-00002`, …) where each edge clears ≥95% Average Nucleotide Identity (ANI) and `max(AF_ref, AF_query) ≥ 50%` aligned fraction (distant members in a component need not both clear pairwise thresholds). Every retained genome's KO-annotated CDSs are indexed in Salmon (`--keepDuplicates`; note that retaining duplicate sequences preserves pangenome presence without uniquely resolving reads that map ambiguously across identical copies).
- **Genome- and species-cluster-level profiling:** `Sylph` estimates taxonomic and sequence abundance against retained whole-genome assemblies, and `Salmon` estimates gene and KO abundance (read counts and Transcripts Per Million, TPM), KO detection per genome and cluster, and KEGG pathway coverage and abundance against KO-annotated CDSs. Outputs are written per sample as Parquet tables and merged across samples into NetCDF (`xarray`) datasets:
  - Per-gene read counts and TPMs are split across a gene's KOs by default.
  - At the species-cluster (`genome_clusters`) level, additive abundance counts/TPMs sum across member genomes; `feature_prevalence` counts how many member genomes in the cluster have a detected KO in that sample (`feature_prevalence-binary` is 1 if any member is detected, and `feature_prevalence-ratio` divides that count by the number of indexed genomes in the cluster); and pathway coverage is recomputed on the cluster's KO union (so high cluster coverage does not require any single genome to encode the full pathway).
- **Catalog-scaling features (`v1.1.0`):**
  - **Primary acceleration option:** Lossless exact protein deduplication (`--cluster_proteins true --protein_clustering_mode exact`) deduplicates identical normalized amino-acid sequences prior to `KOfamScan` and propagates KO calls back to all member CDSs while preserving per-genome Salmon resolution.
  - **Experimental options:** `eggNOG-mapper` KO calling (`--annotation_backend eggnog`), approximate `MMseqs2 linclust` protein clustering (`--protein_clustering_mode linclust`), EBI MGnify pre-annotated genome ingestion, and read-guided Sylph GTDB pre-filtering.
  - Annotation and pathway database provenance recorded in `build/tethys/index/config.json`.

Current validation establishes workflow execution and selected numerical and computational properties (unit/workflow regression suites, a clean-environment real-binary smoke test, and a synthetic exact-protein-deduplication benchmark). Comparative biological accuracy against other profilers and general performance on large, diverse biological genome collections have not yet been established.

---

## Project Status, Supported Scope & Limitations

- **Release status:** **`v1.1.0`**. See [CHANGELOG.md](CHANGELOG.md) for release notes and [NOTICE](NOTICE) for Apache-2.0 third-party software attributions and KEGG data terms.
- **Primary supported configuration:** Native **Linux `x86_64`** (`-profile conda,linux` or `-profile docker,linux`), local assemblies (`--genomes_dir`), `KOfamScan` (`--annotation_backend kofamscan`, with optional lossless `--cluster_proteins true --protein_clustering_mode exact`), `Salmon` + `Sylph`, and **EMBL-EBI `kegg-pathways-completeness==1.4.4`** (`--pathway_db packaged` or local plain-text `modules_table.tsv`).
- **Experimental / secondary features (not yet biologically benchmarked; use with caution):** `eggNOG-mapper`, `MMseqs2 linclust`, EBI MGnify ingestion, read-guided GTDB pre-filtering, `CheckM2`, and macOS arm64 Docker (`linux/amd64` emulation). Legacy AWS Batch (`-profile awsbatch`) remains on the frozen **`v1.0.0`** release contract (see [AWS Batch Guide](docs/aws_batch.md)).
- **Documented analytical semantics & known limitations:**
  - **Independent `Sylph` vs. `Salmon` profiling & KO detection threshold:** `Salmon` quantifies reads against KO-annotated CDSs, while `Sylph` independently profiles retained whole-genome assemblies. A positive functional signal does not require `Sylph` detection of the same genome, and `Sylph` detection does not guarantee measurable KO abundance. Aggregate KO presence uses the legacy `> 0` estimated-reads rule (`threshold=0`); fractional Salmon EM assignments to ambiguous references can inflate low-abundance KO detection and downstream module completeness. Pass `--salmon_include_mappings true` to retain `mapped.sam` (or `bam`/`sorted.bam`) for downstream ambiguity inspection.
  - **EMBL-EBI pathway completeness (`kegg-pathways-completeness==1.4.4`):** Evaluates 573 packaged KEGG module definitions, normalized from EBI's `0–100` (2-decimal percentage) to `[0.0, 1.0]`, using an `O(V + E)` constant-total-weight DAG dynamic program (custom definitions with unequal path weights fall back to a state-tracking DP whose complexity depends on the number of distinct reachable accumulated weights). Multi-subunit complexes (`+`) receive **proportional subunit credit** (`1/k` per subunit); optional subunits (`-Kxxxxx`) and unknown-step placeholders (`--`) carry weight `0`. Nested module references are not recursively evaluated: with KO-only inputs, 6 wholly nested super-modules (`M00611`–`M00614`, `M00617`–`M00618`) score `0`, while 2 mixed KO/module definitions (`M00615`, `M00616`) can reach `0.5` through their explicit KO components. In packaged EBI `1.4.4`, `M01062` has an upstream trailing-space parsing quirk that caps observed KO-only completeness at `0.75`. Modules with no detected associated KOs may be absent from reported matrices.
  - **Pathway abundance semantics:** Module abundance is computed by summing abundances of all KOs associated with a module. Shared KOs contribute their abundance to every associated module, and optional or alternative KOs can contribute abundance even when contributing little or no completeness. Module abundances are therefore **non-additive across modules** and must not be interpreted as metabolic activity or flux.
  - **Prevalence dtype, missingness & memory:** Merged NetCDF `feature_prevalence` uses signed `int32` (`feature_prevalence-binary` uses `int8` constrained to `{0, 1}`). When running standalone `bin/tethys-merge.py` without `--fillna_with_zeros` (`-z`, a standalone merge CLI flag not exposed as a Nextflow workflow parameter), missing outer-aligned cells use CF `_FillValue = -1` (decoding to `NaN` with `mask_and_scale=True` and raw `-1` with `mask_and_scale=False`). A `0` within an observed sample matrix and a missing coordinate introduced by outer alignment have distinct origins—do not treat missing coordinates automatically as confirmed biological absence. Merged NetCDF files store dense arrays across `(samples, genomes/clusters, features/pathways)`; per-sample Parquet tables under `${outdir}/profile/` avoid cross-sample dense outer-product expansion (while remaining dense over each sample's observed genome and KO axes).
  - **Input trust, integrity verification & KEGG data rights:** In the local EBI engine, pathway definitions are parsed purely from plain-text `modules_table.tsv` (zero pathway-definition pickle deserialization) with optional `--pathway_db_sha256` verification. Scientific index artifacts (`config.json`, `database/*` including `gene_to_data.pkl.gz`, `genome_to_data.pkl.gz`, `genomes.syldb`, and `modules_table.tsv`, plus all `salmon_index/*` files—excluding mutable top-level `logs/` and `tmp/`) are verified against canonical index-relative `md5hashes.json` manifests (and optional `--index_manifest_sha256`) before profiling or updating; manifest-free legacy indexes are rejected by default unless explicitly enabled via the standalone `--allow_unverified_legacy_index` CLI flag. Standalone `--update_with_genomes` updates stage the new sketch, metadata, config, replacement `md5hashes.json`, and execution logs together and publish via backup-and-rollback recovery so failed updates restore the original consistent index. Index pickles (`gene_to_data.pkl.gz`, `genome_to_data.pkl.gz`) remain trusted-source artifacts. External upstream annotation databases (including KOfam HMMs and eggNOG database files/taxonomy pickles when using `--annotation_backend eggnog`) are tracked separately via annotation database fingerprinting (`tethys/annotations.py`, recorded in `index/config.json`) rather than the index `md5hashes.json` manifest, and also remain trusted-source artifacts. Open-source software licenses do not cover Kanehisa Laboratories' KEGG definitions or KOfam HMMs; note that the installed `kegg-pathways-completeness==1.4.4` dependency bundles `modules_table.tsv` and `graphs.pkl`, so locally built runtime images and pathway-enabled indexes contain KEGG-derived definitions—verify KEGG licensing permissions before distributing images or indexes (see [NOTICE](NOTICE)).

---

## Which Workflow Should I Choose?

| Use case | Configuration | Evidence status & notes |
| --- | --- | --- |
| **Standard custom catalog** | `--mode all --genomes_dir ... --samplesheet ... --pathway_db packaged` | **Primary:** Native Linux `x86_64`, `KOfamScan` HMM profiling + EMBL-EBI `1.4.4` pathways |
| **Redundant catalog requiring faster KOfamScan** | Add `--cluster_proteins true --protein_clustering_mode exact` | **Primary acceleration option:** Lossless exact deduplication of identical normalized proteins before `KOfamScan`. Verified on a synthetic Linux `x86_64` fixture (16 conspecific ~59 kb assemblies, 4 target + 496 decoy HMMs, `--mode all`) with zero discrete discrepancies; see [benchmarks/exact_dedup/README.md](benchmarks/exact_dedup/README.md) |
| **Alternative orthology-based annotation** | `--annotation_backend eggnog --eggnog_db ...` | **Experimental:** Uses `eggNOG-mapper` orthology transfer instead of KOfam HMM thresholds (can yield different KO sets; workload-specific runtime and biological accuracy not yet benchmarked) |
| **Approximate protein clustering** | `--cluster_proteins true --protein_clustering_mode linclust` | **Experimental:** `MMseqs2 linclust` transfers KO calls across similar proteins (may alter KO calls across paralogs or fragments) |
| **Pre-annotated EBI MGnify genomes** *(UHGG, marine, oral, etc.)* | `--mgnify_manifest ...` (or `--mgnify_dir ...`) | **Experimental:** Bypasses Pyrodigal and de-novo KO annotation; combine with `--genomes_dir` using `--annotation_backend eggnog` (or `--allow_mixed_annotations true` with KOfam) |
| **Read-guided GTDB catalog** *(optionally + study MAGs)* | `--gtdb_syldb ... --samplesheet ...` | **Experimental:** Screens reads against GTDB first and fetches detected species (or conspecific relatives) instead of indexing all of GTDB |
| **Profile new samples against a prebuilt index** | `--mode profile --index_dir <prev>/build/tethys/index --samplesheet ...` | **Primary:** Skips clustering, gene calling, annotation, and indexing; produces per-sample profiles and merged NetCDF artifacts |
| **Re-merge existing profile outputs** | `--mode merge --index_dir <prev>/build/tethys/index --outdir <dir>` | **Primary:** Rebuilds `${outdir}/artifacts/*.nc` from all sample folders currently under `${outdir}/profile/{tax,func}/` |
| **AWS Batch (`linux/amd64`)** | Complete frozen `v1.0.0` checkout + `-profile awsbatch --skip_checkm2 true` | **Legacy (`v1.0.0` contract):** Requires checking out tag `v1.0.0` with matching frozen `v1.0.0` images and `database.pkl.gz`; do not mix `v1.1.0` images with legacy pickles (see [docs/aws_batch.md](docs/aws_batch.md)) |

---

## Requirements & Installation

- **OS:** Linux or macOS (local/HPC via Micromamba or Docker; cloud via AWS Batch `linux/amd64`).
- **Host tools:** `git`, `curl`, and **Java 17+** (Java 21 recommended; verify with `java -version`).
- **Nextflow:** `>= 26.04.0` (tested with `26.04.4`, required for static typing).

### 1. Install Nextflow and clone the repository

Requires internet access. Note that `export` statements apply only to the current shell (add them to `~/.bashrc` on Linux or `~/.zshrc` on macOS to persist), and `mv` will overwrite an existing `$HOME/.local/bin/nextflow`:

```bash
# Install Nextflow 26.04.4
export NXF_VER=26.04.4
curl -s https://get.nextflow.io | bash
mkdir -p "$HOME/.local/bin"
mv nextflow "$HOME/.local/bin/"
export PATH="$HOME/.local/bin:$PATH"
nextflow -version

# Clone repository (use main or tag v1.1.0; checkout v1.0.0 for legacy AWS Batch)
git clone https://github.com/bcpd/tethys-nf.git
cd tethys-nf
```

<details>
<summary>Optional Linux system packages (separate prerequisites for Conda vs. Docker)</summary>

**Base tools (Ubuntu/Debian):**
```bash
sudo apt-get update && sudo apt-get install -y curl wget git unzip pigz openjdk-17-jre-headless
```

**Base tools (Fedora/RHEL/Rocky):**
```bash
sudo dnf install -y curl wget git unzip pigz java-17-openjdk-headless
```

**Docker (only needed for `-profile docker`):** Install Docker Engine following your distribution's official Docker repository guide, enable the daemon, and add your user to the `docker` group (`sudo usermod -aG docker "$USER"`, then log out and back in).
</details>

### 2. Choose an execution backend

#### Option A — Micromamba / Conda (`-profile conda,linux` or `-profile conda,mac`)
Install Micromamba (requires internet access); Nextflow automatically creates per-process environments under `${projectDir}/.conda` from `envs/build.yml`, `envs/tethys.yml`, `envs/eggnog.yml`, and `envs/checkm2.yml`:

```bash
curl -Ls https://micro.mamba.pm/install.sh | bash
# Open a new terminal, or reload your shell startup file (~/.bashrc on Linux, ~/.zshrc on macOS):
# source ~/.bashrc   # Linux (bash)
# source ~/.zshrc    # macOS (zsh)
micromamba --version
```

*(Optional: to pre-create a standalone named environment outside Nextflow's project cache, run e.g. `micromamba create -n tethys-build -f envs/build.yml -y`. If locking environments with `conda-lock`, lock each spec separately because `envs/checkm2.yml` and `envs/build.yml` pin different Python versions, e.g. `conda-lock lock --micromamba -f envs/build.yml --lockfile conda-lock.build.yml`.)*

#### Option B — Local Docker (`-profile docker,linux` or `-profile docker,mac`)
Requires Docker daemon access, internet access for image builds, Docker Desktop file sharing enabled for your input/output directories, and at least 16 GB RAM allocated to Docker (64 GB if using `--eggnog_dbmem true`). Note that `linux` vs. `mac` profiles configure local execution settings rather than selecting a CPU architecture:

```bash
docker build -f docker/Dockerfile.build  -t tethys-nf-build:latest  .
docker build -f docker/Dockerfile.tethys -t tethys-nf-tethys:latest .
# Optional (required for --annotation_backend eggnog or --cluster_proteins true with linclust):
docker build -f docker/Dockerfile.eggnog -t tethys-nf-eggnog:latest .
```

Explicit external reference databases (`--kofam_db`, `--eggnog_db`, `--gtdb_syldb`, `--gtdb_metadata`, `--gtdb_genomes_dir`, `--mgnify_dir`, `--mgnify_metadata`, `--checkm2_db`) are bind-mounted read-only (`:ro`) in `conf/docker.config`, while `--gtdb_cache_dir` is bind-mounted read-write so downloaded GTDB assemblies persist across runs.

> **Note on CheckM2:** `envs/checkm2.yml` pins `checkm2==1.0.1` (`scikit-learn==0.23.2`), which fails to build from source under modern Python 3.9/setuptools. Pass `--skip_checkm2 true` unless you already have a working CheckM2 environment or prebuilt `tethys-nf-checkm2:latest` image.

---

## Reference Databases

Pass database paths on the CLI, or copy `conf/local.config.example` to `conf/local.config` and uncomment the local paths you use (keep local paths out of `conf/local.config` when running `-profile awsbatch`, and avoid setting `params.gtdb_syldb` globally because it blocks `--mode profile` and `--mode merge`):

1. **KOfam (`--kofam_db`, required for `kofamscan` / `pykofamsearch`):** HMM profiles (`profiles/*.hmm`) and `ko_list`.
   - Download once on a host with Python 3, `tar`, `gunzip`, internet access, and writable storage:
     ```bash
     python3 bin/tethys-download-kofam-db.py --outdir "$PWD/databases/kofam"
     ```
   - Explicit `--kofam_db` directories are validated **strictly read-only** (zero writes or auto-downloads), requiring a `ko_list` with a `knum` header and at least 500 `.hmm` files under `profiles/` (sampling up to 500 HMM files individually with `hmmstat`). Omitting `--kofam_db` on local runs triggers managed download/repair into `${projectDir}/databases/kofam`.
   - `kofamscan` is the default backend; pass `--annotation_backend pykofamsearch` only if your installed PyKOfamSearch version matches your `ko_list` columns.
2. **eggNOG-mapper (`--eggnog_db`, required when de-novo genomes use `--annotation_backend eggnog`):** Pre-downloaded eggNOG-mapper v2 database directory containing `eggnog.db`, `eggnog.taxa.db`, `eggnog.taxa.db.traverse.pkl`, and either `eggnog_proteins.dmnd` (`--eggnog_mode diamond`) or `mmseqs/mmseqs.db*` (`--eggnog_mode mmseqs`: `mmseqs.db`, `.dbtype`, `.index`, `.lookup`). Validated read-only; no auto-download. Not required for MGnify-only builds (or zero-hit GTDB fallback to MGnify).
3. **KEGG pathway definitions (`--pathway_db`, required for `build` / `all`):** Plain-text EMBL-EBI `modules_table.tsv` (columns: `module`, `definition`, `name`, `class`) used by `kegg-pathways-completeness==1.4.4` (**zero pickle loading**).
   - Pass `--pathway_db packaged` to opt into the 573-module `modules_table.tsv` bundled with `kegg-pathways-completeness==1.4.4`, **or** pass a local `modules_table.tsv` file (or directory containing it) along with optional `--pathway_db_sha256 <64-hex>` for digest verification.
   - Binary/gzip/pickle files (`database.pkl.gz`) are rejected on non-`awsbatch` runs, and implicit online KEGG REST downloads are disabled. Users must comply with Kanehisa Laboratories' KEGG licensing terms (see [NOTICE](NOTICE)).
4. **GTDB Sylph sketch & metadata (`--gtdb_syldb`, optional):** Prebuilt GTDB `.syldb` sketch (`k` in `{21, 31}`) for read-guided pre-filtering, plus `--gtdb_metadata` (a single `*_metadata*.tsv[.gz]` file or a directory holding both `bac120_metadata*` and `ar53_metadata*` — required for `--gtdb_strain_mode conspecific` and whenever `--gtdb_syldb` includes non-representative strains) and optional local assembly mirror `--gtdb_genomes_dir`. Note that full GTDB sketches (e.g., r220 `c200`, ~13 GB on disk) require sufficient RAM for `INSPECT_GTDB_SYLDB` and `SYLPH_SCREEN` — tune process memory in a custom config if needed for your sketch size.
5. **CheckM2 (`--checkm2_db`, optional):** Local directory containing `CheckM2_database/*.dmnd` (fallback: `$CHECKM2DB`, then `${projectDir}/databases/checkm2`). Only used when `--skip_checkm2 false`. Note that `VERIFY_CHECKM2_DB` attempts an auto-download if `CheckM2_database/*.dmnd` is absent under the resolved directory (which fails under read-only Docker mounts); supply a complete local CheckM2 database or pass `--skip_checkm2 true`.
6. **Sylph genome sketch:** Built automatically during `build` at `build/tethys/index/database/genomes.syldb`—no separate download required.

---

## Input Formats

### Paired-end samplesheet (`--samplesheet`)
CSV with header `sample_id,fastq_1,fastq_2` (one mate pair per sample; gzipped `.fastq.gz` / `.fq.gz` files are expected by profiling stages):

```csv
sample_id,fastq_1,fastq_2
stool_01,reads/stool_01_R1.fastq.gz,reads/stool_01_R2.fastq.gz
stool_02,reads/stool_02_R1.fastq.gz,reads/stool_02_R2.fastq.gz
```

- Paths may be absolute, relative to the launch directory (checked first) or samplesheet directory, or `s3://` URIs on AWS Batch.
- Every row must have a unique `sample_id` and two distinct mate files. Spaces and dots are allowed, but avoid path separators, glob characters, or the prefix `sample=` (which is stripped during merge).
- Quality-trim and remove host reads before profiling.
- Deprecated `--reads "/path/*_{R1,R2}.fastq.gz"` remains supported (mutually exclusive with `--samplesheet`).

### Local genomes (`--genomes_dir`)
- **Uncompressed FASTA only:** `.fna`, `.fa`, or `.fasta` (discovered recursively; decompress `.gz` files first).
- **Unique filenames/stems & CDS IDs:** Every genome must have a unique filename and stem across all sources, and every CDS gene ID must be unique within and across genomes.
- **Zero-KO genomes:** Assemblies with zero KO hits are excluded from the index and recorded in `build/tethys/preprocess/genomes_excluded.list` (if *every* genome has zero KO hits, preprocessing fails).

### Pre-annotated EBI MGnify inputs (`--mgnify_manifest` or `--mgnify_dir`)
Browse available biome catalogues (human gut/oral/vaginal, cow rumen, pig/mouse/chicken/honeybee/zebrafish gut, marine, rhizosphere, etc.) at [MGnify Genomes](https://www.ebi.ac.uk/metagenomics/browse/genomes/) or download directly from the [EBI MGnify Genomes FTP](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/).

Pass a CSV/TSV manifest (`--mgnify_manifest`) with required columns `genome_id,assembly,eggnog_tsv`, at least one of `ffn` (nucleotide CDS FASTA; takes precedence if both `ffn` and `gff` are provided) or `gff` (GFF3 extracted against `assembly`), optional `faa` (protein FASTA; required if `--skip_checkm2 false`, and whenever supplied its protein IDs must match the CDS inventory), and optional provenance columns (`mgnify_species_id`, `eggnog_db_version`, `catalog_version`). Relative paths resolve strictly against the manifest's directory, and staged basenames must be unique:

```csv
genome_id,assembly,eggnog_tsv,gff,ffn,faa,mgnify_species_id,eggnog_db_version,catalog_version
MGYG000000001,MGYG000000001.fna.gz,MGYG000000001_eggNOG.tsv.gz,MGYG000000001.gff.gz,,MGYG000000001.faa.gz,MGYG000000001,5.0.2,uhgg-v2.0.2
```

Alternatively, pass `--mgnify_dir` pointing to a flat directory or nested EBI FTP tree (`species_catalogue/.../genome/`) with matched bundle filenames (for example: `MGYG000000001.fna.gz`, `MGYG000000001.gff.gz` or `MGYG000000001.ffn.gz`, `MGYG000000001_eggNOG.tsv.gz`, and optional `MGYG000000001.faa.gz`; non-bundle siblings such as `*_rRNA.fasta` and `*_prokka*` are ignored).

---

## Quickstart

> On macOS, use `-profile docker,mac` or `-profile conda,mac`; on Linux, use `-profile docker,linux` or `-profile conda,linux`.

### 0. Minimal smoke run
Populate a clean directory with a small pair of real microbial assemblies and matching paired-end reads (or follow [examples/README.md](examples/README.md) — note that `examples/mini/genomes/sampleA.fna` is only a tiny 12-bp committed placeholder, so use real assemblies in a clean folder for a positive-control check), stage KOfam and pathway DBs, and run:

```bash
nextflow run . -profile conda,linux -resume \
  --mode all \
  --genomes_dir /path/to/mini_genomes \
  --samplesheet /path/to/mini_samplesheet.csv \
  --kofam_db "$PWD/databases/kofam" \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./results-mini
```

### 1. Build an index once (`--mode build`)

Budget ≥16 GB RAM for Salmon/Sylph indexing:

```bash
nextflow run . -profile docker,linux -resume \
  --mode build \
  --genomes_dir /path/to/your_genomes \
  --kofam_db "$PWD/databases/kofam" \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./my_catalog
```

This produces a reusable Tethys index at **`./my_catalog/build/tethys/index/`**.

### 2. Profile samples against a prebuilt index (`--mode profile`)

Profiles every sample in `--samplesheet` and merges outputs automatically:

```bash
nextflow run . -profile docker,linux -resume \
  --mode profile \
  --samplesheet /path/to/samplesheet.csv \
  --index_dir ./my_catalog/build/tethys/index \
  --outdir ./cohort_results
```

### 3. Re-merge existing profile outputs (`--mode merge`)

Rebuilds `${outdir}/artifacts/*.nc` from **all** sample directories currently published under `${outdir}/profile/{tax,func}/` (keep separate cohorts and separate index builds in separate `--outdir` directories; automatic workflow merges do not currently enforce `--require_provenance` across re-used directories):

```bash
nextflow run . -profile docker,linux \
  --mode merge \
  --index_dir ./my_catalog/build/tethys/index \
  --outdir ./cohort_results
```

### 4. Scaling workflows (`v1.1.0`)

**Lossless exact protein deduplication with `KOfamScan` (primary acceleration option for redundant catalogs):**
Deduplicates identical normalized amino-acid sequences (uppercase, stripping trailing `*` stops and whitespace) before `KOfamScan` and maps KO calls back to all member CDSs:
```bash
nextflow run . -profile conda,linux -resume \
  --mode all \
  --genomes_dir /path/to/study_mags \
  --samplesheet /path/to/samplesheet.csv \
  --kofam_db "$PWD/databases/kofam" \
  --cluster_proteins true \
  --protein_clustering_mode exact \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./results_kofam_exact
```

**Experimental — `eggNOG-mapper` + `MMseqs2` cluster-to-annotate:**
Requires `tethys-nf-eggnog:latest` (or `-profile conda`) and ≥16 GB RAM (64 GB if `--eggnog_dbmem true`). Not yet biologically benchmarked against `KOfamScan`:
```bash
nextflow run . -profile docker,linux -resume \
  --mode all \
  --genomes_dir /path/to/study_mags \
  --samplesheet /path/to/samplesheet.csv \
  --annotation_backend eggnog \
  --eggnog_db /data/db/eggnog \
  --cluster_proteins true \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./results_eggnog
```
*(Use `--protein_clustering_mode exact` for lossless deduplication of identical normalized protein sequences without `MMseqs2` clustering; `eggNOG-mapper` itself still uses `tethys-nf-eggnog:latest`.)*

**Experimental — EBI MGnify pre-annotated genomes (bypasses Pyrodigal & KO annotation):**
```bash
nextflow run . -profile docker,linux -resume \
  --mode all \
  --mgnify_manifest /data/mgnify/mgnify_manifest.csv \
  --samplesheet /path/to/samplesheet.csv \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./results_mgnify
```
*(To combine MGnify genomes with custom study MAGs in `--genomes_dir`, add `--annotation_backend eggnog --eggnog_db /data/db/eggnog`, or explicitly allow mixed backends with `--allow_mixed_annotations true` alongside KOfam.)*

**Experimental — Read-guided Sylph GTDB pre-filter + study MAGs (online NCBI retrieval with persistent cache):**
Requires a compatible representative-only `.syldb` sketch (or release-matched `--gtdb_metadata` if the sketch contains non-representative strains), a writable `--gtdb_cache_dir`, and internet access to NCBI Datasets on cache misses:
```bash
nextflow run . -profile docker,linux -resume \
  --mode all \
  --gtdb_syldb /data/db/gtdb-r220-c200-dbv1.syldb \
  --gtdb_cache_dir /data/cache/gtdb_genomes \
  --genomes_dir /path/to/study_mags \
  --samplesheet /path/to/samplesheet.csv \
  --annotation_backend eggnog \
  --eggnog_db /data/db/eggnog \
  --cluster_proteins true \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./results_gtdb_prefilter
```

**Experimental — Offline GTDB retrieval variant (pre-provisioned local GTDB mirror):**
`--gtdb_fetch_source local_only` disables network retrieval during GTDB genome fetching only; Nextflow, Conda/Docker environments, and all reference databases (`--gtdb_syldb`, `--gtdb_metadata`, `--gtdb_genomes_dir`, `--eggnog_db`/`--kofam_db`, `--pathway_db`) must be pre-provisioned before running in an air-gapped environment:
```bash
nextflow run . -profile conda,linux -resume \
  --mode all \
  --gtdb_syldb /data/db/gtdb-r220-c200-dbv1.syldb \
  --gtdb_metadata /data/db/gtdb/metadata_dir \
  --gtdb_genomes_dir /data/db/gtdb/genomes \
  --gtdb_fetch_source local_only \
  --samplesheet /path/to/samplesheet.csv \
  --annotation_backend eggnog \
  --eggnog_db /data/db/eggnog \
  --cluster_proteins true \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./results_gtdb_offline
```

**How GTDB pre-filtering works:**
1. **Screen reads:** Each sample is screened against `--gtdb_syldb` with Sylph (default ≥95% ANI, ≥50 sampled k-mers).
2. **Select species (and optional strains):** Qualifying hits are collapsed per `(species representative, sample)` (summing within-sample `Taxonomic_abundance` and taking `max(Adjusted_ANI)`), filtered across distinct samples, optionally expanded with conspecific relatives from `--gtdb_metadata` (`--gtdb_strain_mode conspecific`, which may include strains not directly observed in the reads), and deduplicated against local or MGnify genomes. Cohort-level selection does not imply detection in every sample or survival after KO filtering.
3. **Fetch assemblies:** Selected accessions are resolved from `--gtdb_genomes_dir` and `--gtdb_cache_dir` first, then retrieved via `--gtdb_fetch_source` (or kept offline with `local_only`), validated as strict IUPAC nucleotide FASTA, and indexed alongside any local/MGnify genomes.

---

## Workflow Modes & Complete Parameter Reference

### Modes (`--mode`)
| Mode | What it does |
| --- | --- |
| `all` *(default)* | Build an index from `--genomes_dir`, `--mgnify_*`, and/or `--gtdb_syldb`, then profile `--samplesheet` and merge outputs |
| `build` | Build a reusable index (`${outdir}/build/tethys/index`); requires `--samplesheet` (or `--reads`) when `--gtdb_syldb` is set |
| `profile` | Profile `--samplesheet` against `--index_dir` and merge outputs |
| `merge` | Rebuild merged NetCDF files under `${outdir}/artifacts/` from existing `${outdir}/profile/{tax,func}/` tables (`--index_dir` inferred from `${outdir}/build/tethys/index` if omitted) |

### Core & compute parameters
| Parameter | Default | Description |
| --- | --- | --- |
| `--mode` | `all` | Workflow mode: `all`, `build`, `profile`, or `merge` |
| `--genomes_dir` | `null` | Directory of uncompressed `.fna`/`.fa`/`.fasta` assemblies (searched recursively; builds require at least one of `--genomes_dir`, `--mgnify_*`, or `--gtdb_syldb`) |
| `--samplesheet` | `null` | Paired-end read CSV (`sample_id,fastq_1,fastq_2`); mutually exclusive with `--reads` |
| `--reads` | `null` | Deprecated paired-end read glob (e.g. `"/path/*_{R1,R2}.fastq.gz"`); mutually exclusive with `--samplesheet` |
| `--index_dir` | `null` | Prebuilt `build/tethys/index` directory (required for `--mode profile`, optional for `merge`) |
| `--outdir` | `results` | Output root directory or `s3://` prefix |
| `--threads` | `8` | Default CPU threads for multi-threaded processes (`>= 1`) |
| `--pathway_db` | `null` | Required on `build`/`all`: local EBI plain-text `modules_table.tsv` (or directory containing it), or `'packaged'` for `kegg-pathways-completeness==1.4.4`'s bundled definitions (`s3://` frozen pickle URI on legacy `awsbatch`) |
| `--pathway_db_sha256` | `null` | Optional 64-hex SHA-256 digest of `--pathway_db` verified before parsing |
| `--index_manifest_sha256` | `null` | Optional 64-hex SHA-256 digest of `index/md5hashes.json` verified across scientific index artifacts (`config.json`, `database/*`, `salmon_index/*`) at preflight and before profiling in `--mode profile` / `merge` (also enables strict merge provenance in `--mode merge`) |
| `--salmon_include_mappings` | `false` | Opt-in: retain and publish Salmon read alignments (`mapped.<fmt>`) under `${outdir}/profile/func/<sample_id>/output/` |
| `--salmon_alignment_format` | `sam` | Alignment format when `--salmon_include_mappings true`: `sam`, `bam`, or `sorted.bam` (`samtools` required only for `bam`/`sorted.bam`; note standalone `bin/tethys-profile-pathway.py` defaults to `sorted.bam` while the Nextflow workflow selects `sam`) |
| `--skip_checkm2` | `false` | Set `true` to skip CheckM2 QC (required in every mode on `-profile awsbatch`) |
| `--checkm2_db` | `null` | Local CheckM2 DB root directory containing `CheckM2_database/*.dmnd` (fallback: `$CHECKM2DB`, then `${projectDir}/databases/checkm2`; attempts download if `.dmnd` is absent) |

### Functional annotation, protein clustering & provenance (`v1.1.0`)
| Parameter | Default | Description |
| --- | --- | --- |
| `--annotation_backend` | `kofamscan` | `kofamscan` *(default)*, `pykofamsearch`, or `eggnog` |
| `--kofam_db` | `null` | Local KOfam directory (validated read-only; omit locally to auto-provision `${projectDir}/databases/kofam`) or S3 prefix (`profiles.tar.gz` + `ko_list` on AWS) |
| `--kofam_cpus` | `null` | Per-task CPUs for `KOFAM_SCAN` (positive integer overrides the default formula; `0` or `null` uses `threads` when `--cluster_proteins true` and `--annotation_chunk_size 0`, else `min(2, threads)`) |
| `--eggnog_db` | `null` | Local eggNOG-mapper v2 database directory (required when de-novo genomes use `--annotation_backend eggnog`) |
| `--eggnog_mode` | `diamond` | `emapper.py` search mode: `diamond` *(default)* or `mmseqs` |
| `--eggnog_cpus` | `null` | Per-task CPUs for `EGGNOG_MAPPER` (`>= 1`; effective default: `threads` when `--cluster_proteins true`, else `min(4, threads)`) |
| `--eggnog_dbmem` | `false` | Pass `--dbmem` to `emapper.py` (loads `eggnog.db` into RAM; sets `maxForks = 1`, 64 GB memory) |
| `--eggnog_extra_args` | `''` | Optional allowlisted `emapper.py` tuning flags (e.g. `--eggnog_extra_args="--sensmode fast --evalue 1e-5"`) |
| `--cluster_proteins` | `false` | Cluster/deduplicate de-novo proteins before annotation and propagate KOs back to all member CDSs |
| `--protein_clustering_mode` | `linclust` | `linclust` *(default, MMseqs2)* or `exact` *(lossless deduplication of identical normalized AA sequences)* |
| `--mmseqs_min_seq_id` | `0.90` | MMseqs2 `linclust` `--min-seq-id` threshold in `(0, 1]` (validated even when clustering is off) |
| `--mmseqs_cov` | `0.80` | MMseqs2 `linclust` `-c` alignment coverage threshold in `(0, 1]` |
| `--mmseqs_cov_mode` | `0` | MMseqs2 `linclust` `--cov-mode` (`0` bidirectional, `1` target, `2` query) |
| `--annotation_chunk_size` | `0` | Split clustered representative `.faa` into chunks of N proteins (`>= 0`; `0` = single chunk; applies only when `--cluster_proteins true`) |
| `--record_annotation_provenance` | `true` | Record `annotation_backend` and DB version/checksum in `index/config.json` (`false` omits `RECORD_KOFAM_META` on plain legacy KOfam builds; always off on `awsbatch`) |
| `--full_db_checksum` | `false` | Compute full-content SHA-256 across selected scientific DB artifacts (`ko_list`, `profiles/*.hmm`, eggNOG DB files) instead of fast sampling above 64 MiB per file or 64 MiB aggregate KOfam HMMs, and full-content Nextflow `-resume` input revision tracking across local mirror/MGnify/cache/index trees (instead of size/mtime sampling above 64 files or 16 MiB); MGnify provenance reports `unavailable` for upstream DB digests |

### EBI MGnify pre-annotated ingestion (`v1.1.0`, experimental)
| Parameter | Default | Description |
| --- | --- | --- |
| `--mgnify_manifest` | `null` | Explicit MGnify CSV/TSV manifest (mutually exclusive with `--mgnify_dir`) |
| `--mgnify_dir` | `null` | Flat or nested EBI FTP directory of MGnify genome bundles |
| `--mgnify_metadata` | `null` | Optional MGnify `genomes-all_metadata.tsv[.gz]` for species-rep provenance (supplies metadata only, not genomes) |
| `--allow_mixed_annotations` | `false` | Explicitly allow combining MGnify (`eggNOG`) with `kofamscan`/`pykofamsearch` de-novo inputs (including potential `--gtdb_syldb` inputs) |

### Read-guided Sylph GTDB pre-filter (`v1.1.0`, experimental)
| Parameter | Default | Description |
| --- | --- | --- |
| `--gtdb_syldb` | `null` | Prebuilt GTDB `.syldb` sketch enabling read-guided pre-filtering (`--mode build` or `all` only) |
| `--prefilter_min_ani` | `95.0` | Minimum `Adjusted_ANI` in `[0, 100]` for Sylph GTDB screening |
| `--prefilter_min_kmers` | `50` | Minimum sampled k-mers (`--min-number-kmers`, `>= 1`) for Sylph screening |
| `--prefilter_min_count_correct` | `3` | Minimum k-mer multiplicity (`--min-count-correct`, `>= 1`) for Sylph ANI correction |
| `--prefilter_min_abundance` | `0.0` | Minimum collapsed within-sample `Taxonomic_abundance` (%) in `[0, 100]` to retain a species |
| `--prefilter_min_samples` | `1` | Minimum distinct samples detecting a species (`>= 1`; `1` = union across samples) |
| `--prefilter_max_species` | `0` | Optional cap on retained species (`>= 0`; `0` = unlimited; ranked by descending sample count, descending max within-sample abundance, then accession) |
| `--prefilter_sylph_options` | `''` | Optional allowlisted Sylph 0.7.0 `sylph profile` flags (`--estimate-unknown`/`-u`, `--no-ci`, `--log-reassignments`, `--read-seq-id`, `-c` with `1 <= c <= db_c`); use `=` syntax, e.g. `--prefilter_sylph_options="--no-ci"` |
| `--prefilter_dedup_policy` | `prefer_local` | Handle overlap with local/MGnify genomes: `prefer_local` *(skip GTDB re-fetch)* or `error` |
| `--gtdb_strain_mode` | `representatives` | Select `representatives` *(default)* or expand `conspecific` strains |
| `--gtdb_metadata` | `null` | GTDB metadata TSV[.gz] or directory (required for `conspecific` mode and strain-inclusive `.syldb` sketches) |
| `--gtdb_max_strains_per_species` | `5` | Maximum total genomes per species including representative in `conspecific` mode (`>= 0`; `0` = unlimited) |
| `--gtdb_min_completeness` | `90.0` | Minimum CheckM completeness (%) in `[0, 100]` for non-representative conspecific strains (rows with missing quality are excluded; representatives are always kept) |
| `--gtdb_max_contamination` | `5.0` | Maximum CheckM contamination (%) in `[0, 100]` for non-representative conspecific strains |
| `--gtdb_genomes_dir` | `null` | Local GTDB/NCBI assembly mirror checked before cache/network (this or `--gtdb_cache_dir` is required for `local_only`) |
| `--gtdb_fetch_source` | `local_then_ncbi` | Retrieval source: `local_then_ncbi`, `local_only`, `local_then_mirror`, or `gtdb_ftp` *(both `local_then_mirror` and `gtdb_ftp` require a per-accession HTTP(S) `--gtdb_mirror_url`; does not unpack release tarballs)* |
| `--gtdb_cache_dir` | `null` | Optional writable persistent cache for fetched GTDB assemblies (`.fna.gz`) |
| `--gtdb_mirror_url` | `null` | Base `http://` or `https://` URL for institutional per-accession mirrors |
| `--gtdb_checksum_manifest` | `null` | Optional TSV (`accession\tsha256`) verifying **decompressed FASTA bytes** for 100% of selected accessions |
| `--gtdb_fail_on_missing` | `true` | Fail if any selected GTDB accession cannot be fetched (`false` skips missing resources only; checksum/FASTA/identity errors and empty combined catalogs remain fatal) |

---

## Running on AWS Batch

`tethys-nf` includes a legacy `-profile awsbatch` setup on the frozen **`v1.0.0`** release contract (standard `KOfamScan` + frozen `database.pkl.gz` pathway archive on AWS Batch + S3; `--skip_checkm2 true` is required). To run on AWS Batch, check out tag `v1.0.0` and use matching frozen `v1.0.0` images—do not mix `v1.1.0` runtime images with a legacy pathway pickle. See the **[AWS Batch Guide](docs/aws_batch.md)** for full setup, execution, and cleanup instructions.

---

## Tutorial

For a step-by-step walkthrough using the human gut mock community (`PRJNA747117`), see **[TUTORIAL.md](TUTORIAL.md)**.

---

## Outputs

All paths below are relative to `--outdir` (conditional outputs appear only when their corresponding feature or database is enabled):

```text
${outdir}/
├── build/
│   ├── prefilter/          # (when --gtdb_syldb) syldb_inspect.json, screens/*.sylph.tsv,
│   │                       # cohort_screen_summary.tsv, selected_accessions.tsv,
│   │                       # deduplicated_accessions.tsv, selection_stats.json,
│   │                       # fetched_inventory.json, prefilter_metadata.json,
│   │                       # missing_accessions.tsv, genomes/*.fna
│   ├── mgnify/             # (when --mgnify_*) assemblies/, cds/, [faa/], gene_inventory.tsv.gz,
│   │                       # mgnify_annotations.tsv.gz, mgnify_inventory.json, mgnify_provenance.json
│   ├── clusters/           # genome_clusters.tsv (PSLC-#####), representatives.tsv
│   ├── prodigal/           # *.faa, *.ffn, *.gff per de-novo genome
│   ├── protein_clusters/   # (when --cluster_proteins true) representatives.faa, chunks/*.faa,
│   │                       # protein_clusters.tsv.gz, chunk_reps.tsv, gene_inventory.tsv.gz, cluster_stats.json
│   ├── kofam/ | eggnog/    # *.kofam.tsv or *.emapper.annotations (+ db_metadata.json for eggnog)
│   ├── checkm2/            # (when --skip_checkm2 false) quality_report.tsv
│   └── tethys/
│       ├── annotations.tsv.gz
│       ├── [annotation_metadata.json]
│       ├── [genome_annotation_sources.tsv]     # canonical v1.1 merge paths
│       ├── manifest.tsv
│       ├── preprocess/     # cds.fasta.gz, feature_mapping.tsv.gz, genomes.tsv.gz, md5hashes.json,
│       │                   # [genomes_excluded.list], [genes_missing_cds_sequences.list], [annotation_metadata.json]
│       └── index/          # salmon_index/, database/genomes.syldb, database/{gene,genome}_to_data.pkl.gz,
│                           # database/modules_table.tsv, config.json, md5hashes.json
├── profile/
│   ├── tax/<sample_id>/output/
│   │   ├── sylph_profile.tsv.gz
│   │   ├── run_provenance.json
│   │   ├── taxonomic_abundance.{genomes,genome_clusters}.parquet
│   │   └── sequence_abundance.{genomes,genome_clusters}.parquet
│   └── func/<sample_id>/output/
│       ├── run_provenance.json
│       ├── gene_abundances.genomes.{number_of_reads,tpm}.parquet
│       ├── feature_abundances.{genomes,genome_clusters}.{number_of_reads,tpm}.parquet
│       ├── feature_prevalence.{genomes,genome_clusters}.parquet
│       ├── feature_prevalence-binary.{genomes,genome_clusters}.parquet
│       ├── feature_prevalence-ratio.genome_clusters.parquet
│       ├── pathway_abundances.{genomes,genome_clusters}.parquet          # (reads + TPM; when pathways enabled)
│       ├── pathway_abundances.{genomes,genome_clusters}.coverage.parquet # (when pathways enabled)
│       └── [mapped.{sam,bam,sorted.bam}]                                 # (when --salmon_include_mappings true)
└── artifacts/
    ├── taxonomic_abundance.{genomes,genome_clusters}.nc                  # contains both taxonomic_abundances & sequence_abundances
    ├── feature.{genomes,genome_clusters}.nc
    └── pathway.{genomes,genome_clusters}.nc
```

*(Note: gene-level abundances remain in per-sample Parquet under `profile/func/<sample_id>/output/gene_abundances.genomes.*.parquet` and are not expanded into merged NetCDF files.)*

---

## Testing & Troubleshooting

### Running the test suite
Requires `nextflow >= 26.04.0`, `skani`, loopback networking (for local HTTP mirror tests), and a Python environment containing `networkx>=3.3`, `pandas`, `pyarrow`, `xarray`, `h5netcdf`, `tqdm`, `pyexeggutor`, `pyfastx`, and `kegg-pathways-completeness==1.4.4` (tests whose optional dependencies are absent skip cleanly):

```bash
python -m unittest discover -s tests -v
```

*(Live AWS Batch, materialized fixture, recorded trace, and golden-directory equivalence tests in `tests/test_aws_portability.py` stay skipped unless their environment variables are set.)*

### Governance, Maintenance & Life-Cycle Policy
- **Maintainer, security & issue triage:** Maintained by the `bcpd/tethys-nf` repository owners. Report bugs, dependency breakages, and security concerns via GitHub Issues (or private security advisory on GitHub for sensitive reports). Dependencies in `envs/*.yml` and `.github/workflows/ci.yml` are reviewed on each release cycle.
- **Automated clean-environment verification:** GitHub Actions (`ubuntu-latest`, native Linux `x86_64`) runs on push to `main` and pull requests with two jobs: (1) an offline unit and workflow test suite (note that tests gated on optional local binaries such as `skani` or `pyfastx` or on live AWS environment variables skip in the lightweight Python job), and (2) a clean-environment real-binary Micromamba end-to-end smoke test exercising `Pyrodigal`, `Skani`, `KOfamScan`, `Salmon`, `Sylph`, and `kegg-pathways-completeness==1.4.4` with per-sample checks. A manual-trigger (`workflow_dispatch`) benchmark workflow (`benchmark-exact-dedup.yml`) runs the synthetic exact-protein-deduplication benchmark and uploads `benchmark_report.md` and `benchmark_report.json` artifacts.
- **Deprecation criteria:** If upstream `Salmon`, `Sylph`, `KOfamScan`, or `kegg-pathways-completeness` introduces breaking changes that cannot be sustained or the repository goes unmaintained for >12 months, the README status banner will be updated to `archived/deprecated` with the last verified release tag and container/environment specs preserved.

### Troubleshooting
- **Shared HPC clusters:** Download KOfam once (`python3 bin/tethys-download-kofam-db.py --outdir /shared/kofam`) and pass `--kofam_db /shared/kofam` (validated read-only) instead of downloading inside jobs. For air-gapped GTDB pre-filtering, extract the GTDB genomes tarball into `--gtdb_genomes_dir` and pass `--gtdb_fetch_source local_only`.
- **Passing flags that start with `--` to string parameters:** Use `=` syntax so Nextflow does not parse the inner option as a workflow parameter, e.g. `--prefilter_sylph_options="--no-ci"` or `--eggnog_extra_args="--sensmode fast"`.
- **Custom tool binaries in standalone scripts:** When invoking `bin/tethys-index.py`, `bin/tethys-profile-taxonomy.py`, or `bin/tethys-profile-pathway.py` directly, you can override `PATH` lookup with `--salmon_executable`, `--samtools_executable`, or `--sylph_executable` (these are Python script CLI flags, not Nextflow workflow parameters).
- **Apple Silicon vs. native `x86_64`:** Running `linux/amd64` Docker images under macOS emulation can produce small containment/abundance shifts in `sylph 0.7.0` paired-end sketching compared to native `x86_64` Linux/AWS hosts; use native Linux `x86_64` for production profiling and benchmarking.
