# 01 — AWS Batch Portability Audit (`tethys-nf`)

**Audit Date:** 2026-12-09  
**Repository State:** Branch `feat/aws-batch`, commit `730b5b6` (tag `pre-aws-baseline`, synced with `origin/main` and `origin/feat/aws-batch`)  
**Nextflow Version:** Required `>=26.04.0` (`nextflow.config:22`); observed local CLI `26.04.4.12445`; CI pinned `NXF_VER=26.04.4` (`.github/workflows/ci.yml:13`)  
**Scope Reference:** `docs/aws_migration/00_scope_and_acceptance.md` (read-only Phase 1 audit; no repository code modified; no AWS resources deployed; full pipeline not executed)

---

## 1. Executive Summary

`tethys-nf` is a Nextflow DSL2 metagenomics gene-catalog building and short-read profiling pipeline using custom Python tooling (`tethys/` + `bin/tethys-*.py`) backed by **Skani**, **Pyrodigal**, **KOfamScan** (default) / **PyKOfamSearch**, **CheckM2** (optional), **Salmon**, **Sylph**, **kegg-pathway-profiler**, and **xarray/h5netcdf**. It does **not** use Kraken2, Bracken, MetaPhlAn, HUMAnN, or GTDB-Tk (the sole mention of GTDB in the repository is a suggestion in `examples/README.md:11` to download two reference bacterial FASTA assemblies for local testing).

### Headline Verdict

- **Can the pipeline run on AWS Batch with configuration changes alone?** **No.**
- **Minimal Migration Scope Classification:** **C — Cross-module or cross-workflow changes** (without architectural rewrite).
- **Confirmed Portability Blockers:** **9** blockers spanning workflow channel wiring (`main.nf`), 11 of 13 process modules (`modules/*.nf`), all 3 container builds (`docker/Dockerfile.*`), and execution configuration (`nextflow.config` + new `conf/awsbatch.config`).
- **Existing Strengths:** The workflow already runs cleanly on Nextflow 26.04.4 with typed records (`SampleReads`), all 13 processes are containerized in `conf/docker.config` with no host-only `local` executor processes, `PROFILE_TAX`/`PROFILE_FUNC`/`MERGE_ARTIFACTS` already stage reads and profile outputs properly as `Path` inputs (unlike an earlier outdated assessment in `aws-deployment.md`), and empirical verification on Nextflow 26.04.4 confirms that `build_phase` emits a `Value`-channel `index_dir` that safely broadcasts across multiple samples in `--mode all`.
- **Key Architectural Finding:** The simplest AWS Batch architecture compatible with observed repository evidence and the `$99` credit / `$0` continuous idle cost constraint in `docs/aws_migration/00_scope_and_acceptance.md` is **1 EC2-backed `x86_64` Managed Compute Environment (`minvCpus=0`)**, **1 Job Queue**, **standard S3 staging** (with KOfam pre-archived to avoid >20,000 `s3:GetObject` calls per genome task), **default AWS ECS-Optimized AMI** (with `awscli` and `procps` baked into the 3 private ECR images), and **encrypted `gp3` EBS** sized for uncompressed `mapped.sam` scratch in `PROFILE_FUNC`. EFS, NAT Gateways, Interface VPC Endpoints, FSx, Wave, Fusion, and multi-queue layouts are **not** required by current repository evidence and would introduce idle cost or unnecessary complexity.

> **Note on existing `aws-deployment.md`:** The tracked file `aws-deployment.md` captures an older pre-`3544af4` assessment containing stale findings (e.g., it states `.github/workflows/ci.yml` uses `NXF_VER=25.04.7` and `MERGE_ARTIFACTS` scans `${outdir}/profile` in all modes; both were already updated in commit `3544af4`). All findings below are derived exclusively from the current `HEAD` (`730b5b6`) and official Nextflow/AWS documentation.

---

## 2. Repository Inventory

### 2.1 Nextflow Version, Features, and Plugins

| Item | Observed Evidence | Notes |
| --- | --- | --- |
| Manifest version constraint | `nextflow.config:22` (`nextflowVersion = '>=26.04.0'`) | `nextflow.config:1` also sets legacy `nextflow.enable.dsl=2`. |
| Local Nextflow CLI | `nextflow version 26.04.4.12445` | Observed via `nextflow -v`. |
| CI Nextflow version | `.github/workflows/ci.yml:13` (`NXF_VER: '26.04.4'`) | Runs on `ubuntu-latest` with Java 21 (Temurin) and Python 3.10. |
| Static typing preview | `main.nf:1` and line 1 of all 13 `modules/*.nf`: `nextflow.enable.types = true` | Nextflow 26.04.4 emits `WARN: Static typing is a preview feature -- syntax and behavior may change in future releases`. |
| Declared plugins | **None** in `nextflow.config` | Nextflow 26.04 bundles `nf-amazon` as a core plugin (e.g., `nf-amazon@3.9.0` observed in `.nextflow.log.1:3`); `awsbatch` / `s3://` automatically loads `nf-amazon`, or it can be explicitly declared in `plugins { id 'nf-amazon' }`. |

### 2.2 Entry Points, Workflows, and Modules

There is no `subworkflows/` directory. All orchestration resides in `main.nf` (292 lines), which imports 13 single-process modules from `modules/*.nf`:

- **Entry workflow (`main.nf:246-292`):** Dispatches on `params.mode` (`all` [default], `build`, `profile`, `merge`).
- **Named workflows in `main.nf`:**
  - `build_phase` (`main.nf:156-210`): Genome discovery → clustering → gene calling → KOfam verification/annotation/concatenation → manifest → preprocess → Tethys index; conditionally CheckM2 verification + prediction.
  - `profile_phase` (`main.nf:212-234`): Computes `index_revision` → runs `PROFILE_TAX` and `PROFILE_FUNC` per sample → collects per-sample parent directories.
  - `merge_phase` (`main.nf:236-244`): Runs `MERGE_ARTIFACTS`.

### 2.3 Configuration Files and Execution Profiles

| File | Role / Observed Behavior |
| --- | --- |
| `nextflow.config` | Default `params`, `manifest.nextflowVersion`, 4 `profiles` (`conda`, `linux`, `mac`, `docker`), per-process `cpus`/`memory`/`time` for 10 of 13 processes, `conda { useMicromamba = true; cacheDir = "${projectDir}/.conda"; createOptions = '-y' }`, and optional auto-include of `conf/local.config` via `new File('conf/local.config')` (`nextflow.config:51-57`). |
| `conf/conda.config` | Enables Micromamba/Conda (`conda.enabled = true`, `process.conda = true`). |
| `conf/docker.config` | Enables Docker (`docker.enabled = true`, `docker.runOptions = '-u $(id -u):$(id -g)'`, `conda.enabled = false`) and maps all 13 processes to 3 local `:latest` image tags. |
| `conf/linux.config` | Sets `params.outdir = params.outdir ?: 'results'` (1 line). |
| `conf/mac.config` | Identical to `conf/linux.config` (1 line). |
| `conf/local.config.example` | Template for untracked `conf/local.config` with host-local paths `/data/db/kofam` and `/data/db/checkm2`. |

### 2.4 Enabled and Conditional Processes

| Process (`modules/*.nf`) | Modes | Multiplicity | Condition / Branching | Container (`conf/docker.config`) | Conda Spec |
| --- | --- | --- | --- | --- | --- |
| `CLUSTER_SKANI` (`cluster_skani.nf`) | `build`, `all` | 1 (all genomes) | Always in `build_phase` | `tethys-nf-build:latest` | `envs/build.yml` |
| `PRODIGAL_PYRO` (`prodigal_pyro.nf`) | `build`, `all` | Per genome | Always in `build_phase` | `tethys-nf-build:latest` | `${projectDir}/envs/build.yml` |
| `VERIFY_KOFAM_DB` (`verify_kofam_db.nf`) | `build`, `all` | 1 | Always in `build_phase`; `.stub` branch if head-node `.stub` file exists | `tethys-nf-build:latest` | `envs/build.yml` |
| `KOFAM_SCAN` (`kofam_scan.nf`) | `build`, `all` | Per genome | Always in `build_phase`; backend `kofamscan` (default) vs `pykofamsearch`; `.stub` branch | `tethys-nf-build:latest` | `envs/build.yml` |
| `CONCAT_KOFAM` (`concat_kofam.nf`) | `build`, `all` | 1 (all `.kofam.tsv`) | Always in `build_phase` | `tethys-nf-build:latest` | `envs/build.yml` |
| `BUILD_MANIFEST` (`build_manifest.nf`) | `build`, `all` | 1 | Always in `build_phase` | `tethys-nf-build:latest` | `envs/build.yml` |
| `TETHYS_PREPROCESS` (`tethys_preprocess.nf`) | `build`, `all` | 1 | Always in `build_phase` | `tethys-nf-tethys:latest` | `envs/tethys.yml` |
| `TETHYS_INDEX` (`tethys_index.nf`) | `build`, `all` | 1 | Always in `build_phase`; optional `--pathway_db` | `tethys-nf-tethys:latest` | `envs/tethys.yml` |
| `VERIFY_CHECKM2_DB` (`verify_checkm2_db.nf`) | `build`, `all` | 1 | Conditional: `!params.skip_checkm2` (default enabled) | `tethys-nf-checkm2:latest` | `envs/checkm2.yml` |
| `CHECKM2` (`checkm2.nf`) | `build`, `all` | 1 (all `.faa`) | Conditional: `!params.skip_checkm2` (default enabled) | `tethys-nf-checkm2:latest` | `envs/checkm2.yml` |
| `PROFILE_TAX` (`profile_tax.nf`) | `profile`, `all` | Per sample | Always in `profile_phase` | `tethys-nf-tethys:latest` | `${projectDir}/envs/tethys.yml` |
| `PROFILE_FUNC` (`profile_func.nf`) | `profile`, `all` | Per sample | Always in `profile_phase` | `tethys-nf-tethys:latest` | `${projectDir}/envs/tethys.yml` |
| `MERGE_ARTIFACTS` (`merge_artifacts.nf`) | `profile`, `merge`, `all` | 1 | Always in `merge_phase`; optional `--index_dir` in `merge` mode | `tethys-nf-tethys:latest` | `${projectDir}/envs/tethys.yml` |

No process declares `executor 'local'` or requires execution outside a container.

### 2.5 Container Images, Registries, and Conda/Pip Dependencies

- **Registries:** None. `conf/docker.config:7-21` uses unprefixed local tags (`tethys-nf-build:latest`, `tethys-nf-tethys:latest`, `tethys-nf-checkm2:latest`).
- **Base image:** All 3 Dockerfiles (`docker/Dockerfile.{build,tethys,checkm2}`) use `FROM mambaorg/micromamba:1.5.10` (floating tag, Debian slim base, non-root default user `$MAMBA_USER`, `ENTRYPOINT ["/usr/local/bin/_entrypoint.sh"]`), install only their respective `envs/*.yml` into `base`, clean caches, and set `ENV PATH=/opt/conda/bin:$PATH`.
- **Missing container contents:** None of the 3 Dockerfiles copy `bin/` or `tethys/`, nor do they install `awscli` or `procps` (`ps`).
- **Lockfiles:** None (`.conda-lock/` documented in `README.md:118-122` is absent).

### 2.6 Helper Scripts (`bin/`), Custom Package (`tethys/`), and External Executables

All 10 scripts in `bin/` have file mode `0644` (`-rw-r--r--`, **no executable bit**). The local `tethys/` package (`tethys/__init__.py`, `index.py`, `profile_pathway.py`, `profile_taxonomy.py`, `utils.py`, version `2025.7.21`) has no `pyproject.toml`/`setup.py` and is loaded exclusively via `PYTHONPATH="${projectDir}:${PYTHONPATH:-}"`.

| Script (`bin/`) | Mode / Shebang | Consuming Process | Python / Package Imports | External Binaries / Shell Commands |
| --- | --- | --- | --- | --- |
| `append_geneid_to_prodigal_gff.py` | `0644` / `#!/usr/bin/env python3` | `PRODIGAL_PYRO` | stdlib (`sys`) — pass-through | None (`PRODIGAL_PYRO` runs `pyrodigal`) |
| `edgelist_to_clusters.py` | `0644` / `#!/usr/bin/env python3` | `CLUSTER_SKANI` | stdlib + `networkx` | None (`CLUSTER_SKANI` runs `skani`, `cut`, `tail`) |
| `tethys-build-manifest.py` | `0644` / `#!/usr/bin/env python3` | `BUILD_MANIFEST` | stdlib | None |
| `tethys-download-kofam-db.py` | `0644` / `#!/usr/bin/env python3` | `VERIFY_KOFAM_DB` | stdlib (`tarfile`, `urllib`) | `curl` (optional, falls back to `urllib`), `tar`, `gunzip` |
| `tethys-preprocess.py` | `0644` / `#!/usr/bin/env python` | `TETHYS_PREPROCESS` | `pandas`, `tqdm`, `pyfastx`, `pyexeggutor`, **`tethys.utils`** | None |
| `tethys-index.py` | `0644` / `#!/usr/bin/env python` | `TETHYS_INDEX` | `tqdm`, `pyexeggutor`, `kegg_pathway_profiler`, **`tethys.index`** | `salmon`, `sylph`, optional `build-pathway-database.py` (via `RunShellCommand`) |
| `tethys-profile-taxonomy.py` | `0644` / `#!/usr/bin/env python` | `PROFILE_TAX` | `pandas`, `xarray`, `tqdm`, `pyexeggutor`, **`tethys.profile_taxonomy`** (`tethys.utils`) | `sylph`, `mv`, `gzip` (via `RunShellCommand`) |
| `tethys-profile-pathway.py` | `0644` / `#!/usr/bin/env python` | `PROFILE_FUNC` | `pandas`, `tqdm`, `pyexeggutor`, `kegg_pathway_profiler`, **`tethys.index`**, **`tethys.profile_pathway`** (`tethys.utils`) | `salmon`, `samtools` (if `bam`/`sorted.bam`), `rm`, `gzip` (via `RunShellCommand`) |
| `tethys-merge.py` | `0644` / `#!/usr/bin/env python` | `MERGE_ARTIFACTS` | `pandas`, `tqdm`, `xarray`, `h5netcdf`, `pyexeggutor`, **`tethys.profile_taxonomy`**, **`tethys.profile_pathway`** | None |
| `tethys-info.py` | `0644` / `#!/usr/bin/env python` | None (manual CLI utility) | `pyexeggutor`, `fastparquet`, `xarray` | None |

Additional shell/CLI dependencies invoked directly in module `script:` blocks: `bash` features (`set -euo pipefail`, process substitution `< <(...)` in `cluster_skani.nf:65` and `verify_kofam_db.nf:59,91`, `compgen -G` in `verify_checkm2_db.nf:31,34,38,49`), `find`, `head`, `grep`, `wc`, `tr`, `cut`, `tail`, `hmmstat`, `exec_annotation`, `pykofamsearch`, `pyrodigal`, `skani`, and `checkm2`.

### 2.7 Existing Tests, Fixtures, and Schemas

- **Automated tests:** `tests/test_hardening.py` (13 unit/source-assertion tests) and `tests/test_workflow.py` (6 Nextflow workflow tests using local mocked `bin/` scripts + 1 real `tethys-merge.py` Parquet-to-NetCDF test). Run in GitHub Actions (`.github/workflows/ci.yml`).
- **Committed example fixture (`examples/mini/`):** Contains `genomes/sampleA.fna` (22 B, 12 bp: `>sampleA\nATGCATGCATGC`), `reads/sampleA_R1.fastq.gz` & `sampleA_R2.fastq.gz` (66 B each, 1 read of 8 bp: `ACGTACGT`), `samplesheet.csv` (1 sample), and `params.json`. **Not a biologically viable golden baseline** (too short for Pyrodigal ORFs or Skani/Sylph 31-mers).
- **Reference outputs / snapshots:** None committed. (Untracked local `results/build/` contains historical partial build outputs from 452 `MGYG*` genomes totaling 1.5 GB in `prodigal/` and 17 `.kofam.tsv` files totaling ~107 MB, with a 0-byte `manifest.tsv`.)
- **Documentation schemas:** `schema/*.yaml` (4 conceptual stage-description YAML files; not a `nextflow_schema.json`).

---

## 3. Confirmed Portability Blockers (Classification 1)

Every item below will deterministically fail on AWS Batch (EC2 + S3) if left unmodified.

### B1. Hardcoded Head-Node `${projectDir}/bin/...` and `PYTHONPATH="${projectDir}"` Across 9 Modules

- **Locations:**
  - `modules/cluster_skani.nf:59`
  - `modules/prodigal_pyro.nf:34`
  - `modules/verify_kofam_db.nf:21,72,97`
  - `modules/build_manifest.nf:51`
  - `modules/tethys_preprocess.nf:19,21`
  - `modules/tethys_index.nf:23,25`
  - `modules/profile_tax.nf:36,41`
  - `modules/profile_func.nf:36,40`
  - `modules/merge_artifacts.nf:26,28`
- **Relevant Code Snippets:**
  ```groovy
  // modules/tethys_preprocess.nf:19-21
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/tethys/preprocess
  python "${projectDir}/bin/tethys-preprocess.py" \
  ```
  ```groovy
  // modules/profile_tax.nf:36,41
  export PYTHONPATH=${shellQuote(projectDir)}:\${PYTHONPATH:-}
  ...
  python ${shellQuote("${projectDir}/bin/tethys-profile-taxonomy.py")} \
  ```
- **Explanation & Supporting Evidence:** On AWS Batch, `${projectDir}` expands to the local directory path on the launch host (e.g., `/Users/pedrodimitriu/repos/tethys-nf` or an EC2 driver directory), which does **not** exist inside remote AWS Batch task containers. While Nextflow's `awsbatch` executor can upload root `bin/` scripts to S3 and place `$PWD/nextflow-bin` on `$PATH` (verified in Nextflow AWS Batch docs), (1) modules bypass `$PATH` by explicitly calling `python "${projectDir}/bin/..."`, (2) all 10 `bin/*.py` scripts have mode `0644` (non-executable), and (3) Nextflow **never** auto-stages the sibling `tethys/` package directory to S3, so `from tethys... import ...` fails in all 5 `tethys-*.py` tasks.
- **Proposed Minimal Remediation:** Bundle `bin/` and `tethys/` into the pipeline Docker images (e.g., `/opt/tethys`) and set `ENV TETHYS_APP_DIR=/opt/tethys PYTHONPATH=/opt/tethys` in the Dockerfiles. In the 9 modules, resolve the app root as `APP_DIR="${TETHYS_APP_DIR:-${projectDir}}"` (or a Nextflow parameter/ext override) so containers use `/opt/tethys/bin/...` and `/opt/tethys` on `PYTHONPATH`, while local Conda execution and `tests/test_workflow.py` (which creates non-executable mock scripts in a temporary `${projectDir}/bin/`) continue working unchanged.

---

### B2. Non-Deployable Container Images: Local-Only Tags, Missing Pipeline Code, Missing `awscli` and `procps` (`ps`), and Apple Silicon Build Architecture Mismatch

- **Locations:**
  - `conf/docker.config:7-21`
  - `docker/Dockerfile.build:1-7`
  - `docker/Dockerfile.tethys:1-7`
  - `docker/Dockerfile.checkm2:1-7`
- **Relevant Code Snippets:**
  ```groovy
  // conf/docker.config:7-21
  withName: CLUSTER_SKANI        { container = 'tethys-nf-build:latest' }
  ...
  withName: TETHYS_PREPROCESS    { container = 'tethys-nf-tethys:latest' }
  ...
  withName: CHECKM2              { container = 'tethys-nf-checkm2:latest' }
  ```
  ```dockerfile
  # docker/Dockerfile.tethys:1-7
  FROM mambaorg/micromamba:1.5.10
  COPY --chown=$MAMBA_USER:$MAMBA_USER envs/tethys.yml /tmp/env.yml
  RUN micromamba install -y -n base -f /tmp/env.yml \
      && micromamba clean --all --yes
  ENV PATH=/opt/conda/bin:$PATH
  ```
- **Explanation & Supporting Evidence:**
  1. **Unreachable local image names:** AWS Batch EC2 workers cannot pull local `:latest` images without a reachable registry (e.g., private Amazon ECR).
  2. **Missing `awscli`:** Per official Nextflow `awsbatch` documentation, without Wave/Fusion or a custom AMI mounting `aws.batch.cliPath`, every task container must have `aws` on `$PATH` so Nextflow's `.command.run` can execute `aws s3 cp` for S3 input/output staging. `mambaorg/micromamba:1.5.10` (Debian slim) does not include `awscli`.
  3. **Missing `procps` (`ps`):** Nextflow's task wrapper requires `ps` to collect task metrics (and `-with-report` / `-with-trace`, which are used in `README.md:143`, `TUTORIAL.md:241`, and `tests/test_workflow.py:159`). Minimal `mambaorg/micromamba` Debian-slim images omit `procps`, causing task failure (`Command 'ps' required by nextflow to collect task metrics cannot be found`).
  4. **Missing pipeline code:** Neither `bin/` nor `tethys/` is copied into the images (coupled with B1).
  5. **Host CPU architecture mismatch:** The local development host is macOS Apple Silicon (`arm64`, per `docs/aws_migration/00_scope_and_acceptance.md:11`). Running the documented `docker build` commands (`README.md:59-61`) without `--platform linux/amd64` builds `linux/arm64` images, which fail with `exec format error` on `x86_64` AWS Batch EC2 instances. Conversely, exact pinned bioconda versions (`kofamscan=1.3.0`, `salmon>=1.10,<1.11`, `skani=0.2.1`, `checkm2==1.0.1` + Python 3.9 TensorFlow) target `linux-64` (`x86_64`) and lack verified `linux-aarch64` solveability.
- **Proposed Minimal Remediation:** Update all 3 Dockerfiles to install `procps` (and `awscli` / AWS CLI v2 so the default AWS ECS-Optimized AMI works with zero custom AMI maintenance) and copy required `bin/` (and `tethys/` in `Dockerfile.tethys`). Build explicitly with `--platform linux/amd64`, push immutable tags/digests to private Amazon ECR, and map them in a new `conf/awsbatch.config` while keeping `conf/docker.config` intact for local runs.

---

### B3. Shared-Filesystem Dependency Between `BUILD_MANIFEST` and `TETHYS_PREPROCESS` (Ephemeral `.ffn` Workdir Paths)

- **Locations:**
  - `main.nf:196-197`
  - `modules/build_manifest.nf:41-56`
  - `modules/tethys_preprocess.nf:9-26`
  - `bin/tethys-preprocess.py:73-74`
- **Relevant Code Snippets:**
  ```groovy
  // modules/build_manifest.nf:44-48
  with open('ffn_files.relative.list') as in_handle, open('ffn_files.list', 'w') as out_handle:
      for line in in_handle:
          path = line.strip()
          if path:
              out_handle.write(f"{Path(path).resolve()}\\n")
  ```
  ```groovy
  // modules/tethys_preprocess.nf:9-11
  input:
  manifest: Path
  annotations: Path
  ```
  ```python
  # bin/tethys-preprocess.py:73-74
  for id_genome, cds_filepath in tqdm(df_input["cds"].items(), ...):
      for id_gene, seq in pyfastx.Fasta(cds_filepath, build_index=False):
  ```
- **Explanation & Supporting Evidence:** On local POSIX systems, `Path(path).resolve()` resolves Nextflow's symlink into `PRODIGAL_PYRO`'s work directory (`work/xx/yyyy/build/prodigal/<id>.ffn`), which remains readable by `TETHYS_PREPROCESS` on the same shared host. On AWS Batch, `BUILD_MANIFEST` and `TETHYS_PREPROCESS` run in **separate ephemeral containers** (potentially on different EC2 instances), and Nextflow stages files by copy (not shared POSIX symlink). `Path(path).resolve()` inside `BUILD_MANIFEST` writes an ephemeral container-local path (e.g., `/tmp/nxf.XXXXXX/<id>.ffn`) into `manifest.tsv`. Because `TETHYS_PREPROCESS` does **not** declare `ffn_files` as a `Path` input, those `.ffn` files are never staged into `TETHYS_PREPROCESS`, and `pyfastx.Fasta(cds_filepath)` immediately fails with `FileNotFoundError`.
- **Proposed Minimal Remediation:** Pass `ffnFiles` (`List<Path>`) into `TETHYS_PREPROCESS` with `stageAs ffn_files, 'ffn/*'`. Inside `TETHYS_PREPROCESS`, generate a task-local copy of `manifest.tsv` that rewrites column 3 (`cds`) to `ffn/<id_genome>.ffn` (when the staged file exists) before calling `tethys-preprocess.py`, preserving the published `build/tethys/manifest.tsv` format and backward compatibility for standalone `tethys-preprocess.py` invocations. *(Note: `tests/test_hardening.py:98-101` asserts `Path(path).resolve()` in `modules/build_manifest.nf`; preserving `BUILD_MANIFEST` and resolving staged `.ffn` paths inside `TETHYS_PREPROCESS` avoids breaking that test, or both can be updated cleanly together.)*

---

### B4. Shared-Filesystem Dependency Between `BUILD_MANIFEST`, `TETHYS_PREPROCESS`, and `TETHYS_INDEX` (Unstaged Genome Assemblies for `sylph sketch`)

- **Locations:**
  - `main.nf:175-176,196-198`
  - `modules/build_manifest.nf:14,38,51-56`
  - `bin/tethys-preprocess.py:129-132`
  - `modules/tethys_index.nf:9-32`
  - `bin/tethys-index.py:235-253`
  - `tethys/index.py:157-159`
  - Downstream coupling: `bin/tethys-profile-taxonomy.py:182-197,224`
- **Relevant Code Snippets:**
  ```groovy
  // main.nf:175-176
  genomePaths = genomeFiles
    .map { files -> files.collect { genome -> genome.toAbsolutePath().toString() } }
  ```
  ```python
  # bin/tethys-index.py:238-242
  with open_file_writer(genome_filepaths) as f:
      for id_genome, data in tqdm(genome_to_data.items(), ...):
          print(data["filepath"], file=f)
  cmd_sylph_genomes_sketcher = run_sylph_genomes_sketcher(..., genome_filepaths=genome_filepaths, ...)
  ```
  ```python
  # bin/tethys-profile-taxonomy.py:182-186,196
  genome_to_data = read_pickle(os.path.join(opts.index_directory, "database", "genome_to_data.pkl.gz"))
  for id_genome, data in tqdm(genome_to_data.items(), ...):
      genomefilepath_to_genomeid[data["filepath"]] = id_genome
  ...
  genome_to_abundance.index = genome_to_abundance.index.map(lambda filepath: genomefilepath_to_genomeid[filepath])
  ```
- **Explanation & Supporting Evidence:**
  1. `main.nf:176` converts `genomeFiles` (`Path`) into raw strings via `genome.toAbsolutePath().toString()`. On `S3Path` (`nf-amazon`), `.toString()` drops the `s3://` scheme (yielding `/bucket/key`); on local inputs it emits a head-node path.
  2. `BUILD_MANIFEST` writes those raw strings into column 2 of `manifest.tsv`, and `TETHYS_PREPROCESS` copies column 2 into `genomes.tsv.gz`.
  3. `TETHYS_INDEX` receives **only** `preprocess_dir: Path` and never stages `genomeFiles`. `tethys-index.py:237-253` feeds those unstaged strings directly to `sylph sketch --gl genome_filepaths.list`. Inside an AWS Batch container, neither head-node paths nor S3 keys exist on local disk, so `sylph sketch` fails immediately.
  4. **Critical scientific-equivalence coupling:** `sylph sketch` stores the exact filepath string from `genome_filepaths.list` inside `database/genomes.syldb`, and `tethys-profile-taxonomy.py:196,224` looks up Sylph's `Genome_file` output column in `genomefilepath_to_genomeid` (loaded from `database/genome_to_data.pkl.gz`). Both files **must** contain identical key strings for every genome.
- **Proposed Minimal Remediation:** Pass `genomeFiles` (`List<Path>`) into `TETHYS_INDEX` with `stageAs genome_files, 'genomes/*'`. Inside `TETHYS_INDEX`, generate a task-local `genomes.tsv.gz` that maps each `id_genome` from `${preprocess_dir}/genomes.tsv.gz` to its staged relative path `genomes/<basename>` and pass that file (`-g`) to `tethys-index.py`. Because `tethys-index.py` writes those exact relative strings into both `genome_to_data.pkl.gz` and `genome_filepaths.list` for `sylph sketch`, the `genomes.syldb` ↔ `genome_to_data.pkl.gz` mapping remains 100% consistent and portable across local and AWS runs, and `PROFILE_TAX` outputs identical `id_genome` tables. (Also use `genome.toUriString()` rather than `toAbsolutePath().toString()` for provenance strings in `manifest.tsv` so S3 URIs are not mangled.)

---

### B5. Unstaged `kofam_db`, Runtime Download/Mutation in Ephemeral Containers, and Head-Node `new File` `.stub` Checks

- **Locations:**
  - `main.nf:188-192`
  - `modules/verify_kofam_db.nf:12-32,37-102`
  - `modules/kofam_scan.nf:14,23-36,60-66`
- **Relevant Code Snippets:**
  ```groovy
  // modules/verify_kofam_db.nf:12-23
  input:
  kofam_param: String?
  output:
  db_dir: String = task.ext.verified_dir
  script:
  def dbDir = (kofam_param ?: "${projectDir}/databases/kofam").toString()
  def stubFlag = new File("${dbDir}/.stub").exists()
  task.ext.verified_dir = dbDir
  ```
  ```groovy
  // modules/kofam_scan.nf:14,27,60-63
  tuple(faa: Path, kofam_dir: String, annotation_backend: String)
  ...
  def stubFlag = new File("${kofam_dir}/.stub").exists()
  ...
  exec_annotation --profile '${kofamDirEsc}/profiles' --ko-list '${kofamDirEsc}/ko_list' ...
  ```
- **Explanation & Supporting Evidence:**
  1. `kofam_db` is passed as `String?` (not `Path`), so Nextflow **never stages** it from S3 into `VERIFY_KOFAM_DB` or `KOFAM_SCAN`.
  2. When unset, it defaults to head-node local path `${projectDir}/databases/kofam`.
  3. If `--kofam_db s3://bucket/kofam` is passed, `mkdir -p 's3://bucket/kofam'` creates a literal relative directory `s3:/bucket/kofam` inside `VERIFY_KOFAM_DB`'s container, triggers a multi-GB runtime download from `https://www.genome.jp/ftp/db/kofam/`, and then **discards the entire downloaded database** when the ephemeral AWS Batch container exits!
  4. `KOFAM_SCAN` receives `kofam_dir: String` and passes `'s3://bucket/kofam/profiles'` (or a local path) directly to `exec_annotation` / `pykofamsearch`, which cannot read S3 URIs or missing host paths.
  5. `new File("${dbDir}/.stub").exists()` (`verify_kofam_db.nf:22`, `kofam_scan.nf:27`) executes in Groovy on the head node; `java.io.File` does not understand `s3://` URIs and always returns `false`.
- **Proposed Minimal Remediation:** For AWS Batch (and optionally uniformly via staged `Path`), require pre-provisioned read-only KOfam resources on S3 and pass them as staged `Path` inputs into `KOFAM_SCAN` (with `VERIFY_KOFAM_DB` acting in read-only validation mode or bypassed when a pre-validated S3 archive/directory is supplied, never downloading or `rm -rf`-ing in cloud runs). **Important S3 optimization:** Because extracted KOfam `profiles/` contains >20,000 individual `.hmm` files, accept either an extracted directory (preserving local UX) **or** a compressed archive (`profiles.tar.gz` + `ko_list`, 2 S3 objects) staged by Nextflow and unpacked to local container scratch, avoiding >20,000 `s3:GetObject` calls per genome task without needing EFS. Replace `new File(.../.stub)` with a staged-file check (or explicit boolean flag for stub testing).

---

### B6. Unstaged `checkm2_db`, Host Environment Variable `env('CHECKM2DB')` Leakage, S3 Scheme Stripping, and Ephemeral Runtime Download

- **Locations:**
  - `main.nf:200-203`
  - `modules/verify_checkm2_db.nf:12-21,26-55`
  - `modules/checkm2.nf:11-12,25-44`
- **Relevant Code Snippets:**
  ```groovy
  // modules/verify_checkm2_db.nf:12-21
  input:
  checkm2_param: String?
  output:
  db_dir: String = task.ext.verified_dir
  script:
  def dbDir = file(checkm2_param ?: (env('CHECKM2DB') ?: "${projectDir}/databases/checkm2")).toString()
  ```
  ```groovy
  // modules/checkm2.nf:11-12,33
  input:
  tuple(faa_files: List<Path>, db_dir: String)
  ...
  for candidate in "\$db_dir"/CheckM2_database/*.dmnd; do
  ```
- **Explanation & Supporting Evidence:**
  1. `verify_checkm2_db.nf:19` reads the head-node environment variable `env('CHECKM2DB')` or falls back to `${projectDir}/databases/checkm2`.
  2. Calling `file(checkm2_param).toString()` on an S3 URI (`s3://bucket/checkm2`) **strips the `s3://` scheme**, returning `/bucket/checkm2`.
  3. `VERIFY_CHECKM2_DB` downloads the CheckM2 DIAMOND database into the ephemeral container and returns only a `String` (`task.ext.verified_dir`).
  4. `CHECKM2` accepts `db_dir: String` (unstaged), so Nextflow never downloads the `.dmnd` database into `CHECKM2`'s container, and the `for candidate in "$db_dir"/CheckM2_database/*.dmnd` check immediately exits 1 (`Unable to locate DIAMOND database`).
- **Proposed Minimal Remediation:** Stage `checkm2_db` as a `Path` input (accepting either the `.dmnd` file directly or the directory containing `CheckM2_database/*.dmnd`) into `CHECKM2` (e.g., `stageAs db_dir, 'checkm2_db'`), disabling runtime download/mutation in `awsbatch` mode and never calling `.toString()` on `S3Path` or reading `env('CHECKM2DB')` on cloud profiles. Preserve local `--checkm2_db` / `$CHECKM2DB` behavior in non-cloud profiles and update `tests/test_workflow.py:250-290` accordingly.

---

### B7. Unstaged Optional `pathway_db` in `TETHYS_INDEX`

- **Locations:**
  - `main.nf:198`
  - `modules/tethys_index.nf:11,20,31`
  - `bin/tethys-index.py:177-180`
- **Relevant Code Snippets:**
  ```groovy
  // modules/tethys_index.nf:11,20,31
  pathway_db: String?
  ...
  def pdb = pathway_db ? "--pathway_database ${pathway_db}" : ''
  ```
  ```python
  # bin/tethys-index.py:179
  shutil.copy(opts.pathway_database, os.path.join(opts.index_directory, "database", "pathway_to_data.pkl.gz"), follow_symlinks=True)
  ```
- **Explanation & Supporting Evidence:** Because `pathway_db` is typed `String?`, Nextflow does not stage the file into `TETHYS_INDEX`. Passing `--pathway_db s3://bucket/refs/pathway.pkl.gz` (or a local path on the launch host) causes `shutil.copy()` inside the Batch container to fail with `FileNotFoundError`. (Additionally, `${pathway_db}` is unquoted in `tethys_index.nf:20`.)
- **Proposed Minimal Remediation:** Change `TETHYS_INDEX` input to `pathway_db: Path?` (with `stageAs` or direct staged `Path` and shell quoting), resolving `params.pathway_db ? file(params.pathway_db, checkIfExists: true) : null` in `main.nf` so Nextflow stages the file from S3 or local disk transparently.

---

### B8. `S3Path.toString()` Drops the `s3://` Scheme in `index_revision` and Relative Samplesheet Path Resolution

- **Locations:**
  - `main.nf:64-72` (specifically line 69)
  - `main.nf:219-223` (specifically line 220)
- **Relevant Code Snippets:**
  ```groovy
  // main.nf:64-72
  def direct = file(text)
  if( direct.isFile() ) {
    return direct
  }
  def fromSheet = file("${samplesheet.parent}/${text}")
  if( fromSheet.isFile() ) {
    return fromSheet
  }
  ```
  ```groovy
  // main.nf:219-223
  index_revision = index_dir.map { index ->
    files("${index}/**", type: 'file', hidden: true)
      .collect { entry -> "${index.relativize(entry)}\t${java.nio.file.Files.size(entry)}\t${entry.lastModified()}".toString() }
      .sort()
  }
  ```
- **Explanation & Supporting Evidence:** Verified against `nf-amazon` / Java NIO `S3Path` documentation: string interpolation `"${s3Path}"` invokes `S3Path.toString()`, which omits the `s3://` URI scheme (returning `/bucket/prefix/...`).
  1. In `main.nf:220`, whenever `workDir` is on S3 (`--mode all`) or `--index_dir` is an `s3://` URI (`--mode profile`), `"${index}/**"` evaluates to a **local** path `/bucket/.../**` on the head node. `files(...)` silently returns `[]`, breaking `index_revision` tracking on S3.
  2. In `main.nf:69`, whenever `--samplesheet s3://bucket/path/samplesheet.csv` contains relative FASTQ paths (e.g., `reads/sampleA_R1.fastq.gz`), `"${samplesheet.parent}/${text}"` drops `s3://` and checks `/bucket/path/reads/sampleA_R1.fastq.gz` on the local filesystem, failing with `Samplesheet fastq_1 path not found`.
- **Proposed Minimal Remediation:** Replace `file("${samplesheet.parent}/${text}")` with `samplesheet.parent.resolve(text)` (which preserves the `S3FileSystem` provider on `S3Path` and avoids `//`), and replace `files("${index}/**", ...)` with `files("${index.toUriString()}/**", ...)` (stripping any trailing slash). Update `tests/test_hardening.py:142-146` (which currently asserts the literal string `${samplesheet.parent}/${text}`).

---

### B9. Missing AWS Batch Execution Configuration and Missing Process Resource Directives for `CHECKM2` (Guaranteed OOM at 1024 MiB Default)

- **Locations:**
  - `nextflow.config:25-49`
  - `modules/checkm2.nf:3-9`
  - `modules/verify_kofam_db.nf:7-10`
  - `modules/verify_checkm2_db.nf:7-10`
- **Relevant Code Snippets:**
  ```groovy
  // nextflow.config:25-43
  profiles {
    conda  { includeConfig 'conf/conda.config' }
    linux  { includeConfig 'conf/linux.config' }
    mac    { includeConfig 'conf/mac.config' }
    docker { includeConfig 'conf/docker.config' }
  }
  process {
    withName: CLUSTER_SKANI     { cpus = params.threads; memory = 8.GB; time = '12h' }
    ... // CHECKM2, VERIFY_KOFAM_DB, and VERIFY_CHECKM2_DB are omitted!
  }
  ```
- **Explanation & Supporting Evidence:**
  1. No `awsbatch` profile exists (`executor = 'awsbatch'`, `queue`, `aws.region`, `conda.enabled = false`, `docker.enabled = false`, ECR container URIs).
  2. `CHECKM2`, `VERIFY_KOFAM_DB`, and `VERIFY_CHECKM2_DB` declare **no `cpus`, `memory`, or `time`** anywhere in `nextflow.config` or `modules/*.nf`. Verified in Nextflow's `AwsBatchTaskHandler`: omitted resources default to **`1 vCPU` and `1024 MiB` hard container memory limit** on EC2. Running `checkm2 predict` (DIAMOND alignment against the ~3 GB UniRef100 `.dmnd` database plus TensorFlow/LightGBM model inference) under a `1024 MiB` cgroup hard limit will reliably OOM-kill the container (exit code `137`).
- **Proposed Minimal Remediation:** Add `conf/awsbatch.config` and wire an `awsbatch` profile in `nextflow.config` (disabling `conda.enabled`), and add explicit `cpus`, `memory`, and `time` directives for `CHECKM2` (e.g., `cpus = params.threads`, `memory = 16.GB` or `14.GB` — verified against real runs; see Section 6), `VERIFY_KOFAM_DB`, and `VERIFY_CHECKM2_DB` (plus timeouts and bounded retry strategy for all processes).

---

## 4. Potential Risks Requiring Verification (Classification 2) — Plus Compatible & Out-of-Scope Findings

### 4.1 Potential Portability Risks Requiring Verification (Classification 2)

| ID | Risk & Exact Location | Snippet / Evidence | Impact & Required Verification | Minimal Remediation |
| --- | --- | --- | --- | --- |
| **R1** | **Synthetic S3 parent-directory staging & sample IDs with spaces** (`main.nf:226-229`, `modules/profile_{tax,func}.nf:28`, `modules/merge_artifacts.nf:14-16`) | `tax_out.map { tables -> tables.first().parent.parent }`; `stageAs tax_profiles, 'tax/*'` | `PROFILE_TAX`/`PROFILE_FUNC` emit `Set<Path>` files, not the sample directory itself. `tables.first().parent.parent` constructs a synthetic S3 prefix (`s3://.../profile/tax/<sample_id>`). Additionally, `README.md:97` allows spaces in `sample_id` (e.g., `case A`). Must verify `nf-amazon` `aws s3 cp --recursive` stages synthetic parent prefixes and space-containing sample directory names cleanly into `MERGE_ARTIFACTS` without losing or renaming directories. | Verify on a 2-sample S3 smoke test (including one ID with a space). If `nf-amazon` mishandles synthetic prefixes or spaces, emit the directory `file("profile/tax/${sample_id}")` explicitly or sanitize/quote staging paths. |
| **R2** | **S3 trailing-slash double slashes (`//`), recursive globbing (`**`), and S3 prefix `exists()`/`checkIfExists` collisions** (`main.nf:167-172, 282-286`) | `channel.fromPath("${genomes_dir}/*.fna")` + `.../**/*.fna`; `file("${params.outdir}/profile/tax", checkIfExists: true)` | (1) Passing `--genomes_dir s3://bucket/dir/` or `--outdir s3://bucket/out/` with a trailing slash produces `//` in S3 keys. (2) While Nextflow 26.04.4 local POSIX globbing was empirically verified NOT to duplicate top-level files between `*.fna` and `**/*.fna`, `nf-amazon` S3 globbing must be verified to confirm zero duplicate emissions. (3) `defaultIndex.exists()` and `checkIfExists: true` on S3 virtual directories can encounter `S3ObjectSummaryLookup` sibling-prefix over-listing if sibling prefixes share a leading substring. | Normalize `genomes_dir` and `outdir` by stripping trailing `/` (`replaceFirst('/+$', '')`) and verify S3 globbing in smoke test. |
| **R3** | **Uncompressed SAM scratch storage explosion in `PROFILE_FUNC`** (`modules/profile_func.nf:43`, `tethys/profile_pathway.py:51-57`) | `--salmon_include_mappings --alignment_format sam` → writes `profiling/sample/intermediate/mapped.sam` | `mapped.sam` is **not** published or emitted (so not uploaded to S3), but sits on EC2 local EBS scratch for the duration of `PROFILE_FUNC`. Uncompressed SAM can be 5–20× larger than compressed FASTQ inputs per concurrent task. Because Nextflow's `disk` directive is **ignored** on AWS Batch EC2, undersized EBS root volumes will cause `ENOSPC` crashes (especially when multiple `PROFILE_FUNC` jobs pack onto one EC2 node). | Keep `--salmon_include_mappings --alignment_format sam` unchanged (per scope constraint), measure peak `mapped.sam` size on target reads, and size Launch Template `gp3` EBS volume accordingly (with concurrency limits if needed). |
| **R4** | **KOfam DB S3 fan-out (>20,000 `.hmm` files per `KOFAM_SCAN` task)** (`modules/kofam_scan.nf:14,60-66`) | `KOFAM_SCAN` runs once **per genome** | Staging an extracted KOfam `profiles/` directory from S3 into every per-genome task would trigger >20,000 `s3:GetObject` calls per genome (high latency, S3 request cost, potential throttling). | Store `profiles.tar.gz` + `ko_list` (2 S3 objects) on S3 and extract locally in task scratch; benchmark startup overhead on target genome counts before ever considering EFS. |
| **R5** | **EC2 schedulable-memory mismatch for `8.GB` and `16.GB` tasks** (`nextflow.config:33-42`) | `CLUSTER_SKANI`, `PRODIGAL_PYRO`, `KOFAM_SCAN`, `TETHYS_PREPROCESS`, `PROFILE_TAX`: `8.GB` (8,192 MiB); `TETHYS_INDEX`: `16.GB` (16,384 MiB) | Per AWS Batch docs, OS + ECS agent reserve ~200–600 MiB on 8–16 GiB EC2 instances, leaving ~7,600–7,950 MiB on 8 GiB instances (`m*.large`, `c*.xlarge`) and ~15,400–15,800 MiB on 16 GiB instances (`c*.2xlarge`, `m*.xlarge`). Exact `8.GB` and `16.GB` requests **cannot schedule** on 8 GiB / 16 GiB instances, forcing upsizing to 16 GiB / 32 GiB instances or sticking in `RUNNABLE` forever if CE `maxvCpus` or instance families exclude larger nodes. | Either include `m6i.2xlarge`/`m6a.2xlarge` (8 vCPU / 32 GiB) in the CE (and `maxvCpus >= 8`) **or** set AWS Batch profile memory slightly below nominal instance ceilings (e.g., `7.GB` / `15.GB`) once actual RAM consumption is measured. |
| **R6** | **Missing `time` directives on 11/13 processes and Nextflow 26.04 default Spot retry = `0`** (`nextflow.config:32-43`, `modules/checkm2.nf:8-9`) | Only `CLUSTER_SKANI` (`12h`) and `TETHYS_INDEX` (`24h`) define `time`; only `CHECKM2` defines `errorStrategy 'retry'; maxRetries 2` | (1) Without `time` (mapped to AWS Batch `attemptDurationSeconds`, min 60s), hung tasks can burn the `$50`/`$99` credit budget indefinitely. (2) Since Nextflow 24.10 (including 26.04.4), `aws.batch.maxSpotAttempts` defaults to **`0`**. If Spot instances are used later, any Spot reclamation immediately fails the pipeline unless retries are configured. (3) `CHECKM2`'s retry does not escalate memory/time. | Configure explicit `time` bounds for all 13 processes in `conf/awsbatch.config`, use On-Demand for initial validation, and configure bounded `errorStrategy` + `maxRetries` (and `aws.batch.maxSpotAttempts` only if/when Spot is enabled). |
| **R7** | **`mambaorg/micromamba:1.5.10` non-root `$MAMBA_USER`, `_entrypoint.sh`, and slim utility coverage (`gzip`, `tar`, `find`, `cut`)** (`docker/Dockerfile.*:1-7`) | `FROM mambaorg/micromamba:1.5.10` | Runs as UID `57439` (`mambauser`) with `ENTRYPOINT ["/usr/local/bin/_entrypoint.sh"]`. Must verify writable container scratch/workdir, `aws s3 cp`, `ps`, `gzip`, `tar`, `find`, `cut`, `tail`, `head`, `grep`, `wc`, `tr`, and Nextflow `.command.run` invocation on AWS Batch ECS-optimized EC2. | Verify all 3 rebuilt containers via a minimal AWS Batch container pull/start smoke test before running data. |
| **R8** | **Unpinned dependency ranges, `checkm2==1.0.1` pip solver drift, and implicit KEGG pathway DB internet download** (`envs/*.yml`, `bin/tethys-index.py:38-40,181-191`) | `envs/checkm2.yml:6-13` (duplicate `- pip`, unpinned `tensorflow`/`lightgbm`/`scipy`); `bin/tethys-index.py:38`: `DEFAULT_PATHWAY_DATABASE = ...` | (1) Fresh `linux/amd64` Docker builds may pull incompatible transitive pip packages for `checkm2==1.0.1` on Python 3.9 + `numpy=1.26.4`. (2) If `kegg-pathway-profiler==2024.10.16` does not bundle `data/database.pkl.gz` (not present in local `.conda/` cache, requires checking inside built `tethys` container), omitting `--pathway_db` triggers `build-pathway-database.py --download` over the internet, risking non-reproducibility or network failure. | Verify `docker build --platform linux/amd64` for all 3 images and inspect `python -c "from importlib.resources import files; print(files('kegg_pathway_profiler').joinpath('data/database.pkl.gz').is_file())"` inside `tethys` image. Pre-stage a versioned `pathway_db.pkl.gz` on S3 if not bundled. |
| **R9** | **Typed workflow `Channel<Path>` vs `Value<Path>` signature mismatch & static-typing preview stability** (`main.nf:1, 215, 238-240`) | `workflow profile_phase { take: reads: Channel<SampleReads>; index_dir: Channel<Path> }` | Empirically verified on Nextflow 26.04.4 that `build_phase` emits a runtime `Value` channel so `--mode all` with multiple samples runs all samples without dropping samples 2..N. However, typing `index_dir` as `Channel<Path>` instead of `Value<Path>` weakens compile-time protection against passing a queue channel (which would silently drop samples 2..N). Also `nextflow.enable.types = true` is a preview feature. | Pin `NXF_VER=26.04.4` on launch hosts; optionally tighten `index_dir: Value<Path>` if compatible with Nextflow 26.04.4 static checker. |
| **R10** | **`-resume` persistence across head-node `.nextflow/cache` and S3 `lastModified` timestamps** (`main.nf:221`, `nextflow.config`) | `"${index.relativize(entry)}\t${Files.size(entry)}\t${entry.lastModified()}"` | `-resume` on AWS Batch requires preserving the launch host's `.nextflow/cache` and retaining S3 `workDir` objects. Copying/re-uploading an index on S3 updates S3 `LastModified`, invalidating `index_revision` (and default `cache = true`) even when content is unchanged. | Keep persistent `.nextflow/cache` during iterative runs, document S3 lifecycle retention > resume window, and consider `cache = 'lenient'` in `conf/awsbatch.config` (noting `index_revision` still hashes `entry.lastModified()`). |
| **R11** | **CWD-relative auto-include of `conf/local.config`** (`nextflow.config:51-57`) | `def localConfig = new File('conf/local.config')` | If a user has an untracked `conf/local.config` in the repo root (e.g., setting `params.kofam_db = "/data/db/kofam"`), launching `-profile awsbatch` from the repo root will silently load those local paths and override config defaults! Conversely, launching from outside the repo skips `conf/local.config`. | Guard against `conf/local.config` contamination (do not commit it; pass explicit `--kofam_db` / `--checkm2_db` S3 URIs or guard `local.config` loading when `awsbatch` is active). |
| **R12** | **Uncompressed `.fastq`/`.fq` inputs rejected due to forced `.fastq.gz` `stageAs`** (`main.nf:111,114`, `modules/profile_{tax,func}.nf:23-24`, `bin/tethys-profile-{taxonomy,pathway}.py:84-88,118-122`) | `stageAs fastq_1, 'reads_1.fastq.gz'`; `if magic != b"\x1f\x8b": parser.error(...)` | Pre-existing behavior (not AWS-specific): `--reads` regex accepts uncompressed `.fastq`/`.fq`, and `--samplesheet` accepts any file, yet `PROFILE_TAX`/`PROFILE_FUNC` unconditionally stage as `reads_1.fastq.gz` and Python fails the gzip magic-byte check on uncompressed FASTQs. | Document gzipped FASTQ requirement for AWS Batch runs (do not alter existing staging unless uncompressed inputs are needed). |

### 4.2 Existing Compatible Implementations (Classification 3)

- **Multi-sample channel semantics (verified on Nextflow 26.04.4):**
  - `loadSamplesheet` (`main.nf:77-107`) validates unique `sample_id`s, distinct R1/R2 mates, non-empty samplesheet, and disallows path separators/glob characters in `sample_id`.
  - `build_phase` → `profile_phase` broadcasts `index_dir` and `index_revision` as runtime `Value` channels across all samples in both `--mode profile` and `--mode all` (empirically confirmed on Nextflow 26.04.4 with 3 samples; zero sample loss or positional mismatching).
  - `faa.combine(kofamDb)` (`main.nf:189-191`) and `faaFiles.combine(checkm2Db)` (`main.nf:202`) safely broadcast database outputs across all genomes.
  - `toSortedList` (`main.nf:173,184-185,193,227,229`) guarantees deterministic input ordering for `CLUSTER_SKANI`, `CONCAT_KOFAM`, `BUILD_MANIFEST`, `CHECKM2`, and `MERGE_ARTIFACTS`.
- **Proper `Path` staging in core compute steps:**
  - `CLUSTER_SKANI` (`fasta: List<Path>`), `PRODIGAL_PYRO` (`fasta: Path`), `CONCAT_KOFAM` (`kofam_files: List<Path>`), `CHECKM2` (`stageAs faa_files, 'faa/*'`), `PROFILE_TAX`/`PROFILE_FUNC` (`fastq_1: Path`, `fastq_2: Path`, `index_dir: Path` staged as `'index'`), and `MERGE_ARTIFACTS` (`tax_profiles: List<Path>`, `func_profiles: List<Path>`, `index_dir: Path?` in `profile`/`all` modes) already use proper Nextflow `Path` inputs.
- **S3 `publishDir` mode:** All 11 publishing processes use `publishDir "${params.outdir}", mode: 'copy', overwrite: true` (no `symlink` mode, which is incompatible with S3).
- **No host-only/local-only processes:** All 13 processes have container mappings and require no GPU, MPI, or shared-memory IPC across tasks.
- **Containerized tool discovery:** `tethys-index.py`, `tethys-profile-taxonomy.py`, and `tethys-profile-pathway.py` auto-discover `salmon`, `samtools`, and `sylph` via `shutil.which(...)` on `$PATH`, matching `ENV PATH=/opt/conda/bin:$PATH`.
- **Clean merge failure semantics:** `tethys/utils.py:20-21` and `bin/tethys-merge.py:38-45` fail fast on partial/corrupt sample tables and duplicate normalized sample IDs rather than silently losing samples.
- **No hardcoded credentials or account IDs** found anywhere in tracked repository files.

### 4.3 Optional Improvements Outside Migration Scope (Classification 4)

- Adding `nextflow_schema.json` for CLI parameter validation (not required by native AWS Batch).
- Committing `.conda-lock/*.yml` files (improves long-term reproducibility, optional if immutable ECR image digests are built and archived).
- Removing the duplicate `- pip` line at `envs/checkm2.yml:10-11`.
- Replacing static `tag "kofam"` in `modules/kofam_scan.nf:8` with `tag { faa.baseName }` for clearer Batch job logs.
- Switching `PROFILE_FUNC` from `--alignment_format sam` to `bam` or disabling `--salmon_include_mappings` (would alter intermediate/analytical behavior; strictly out of scope for Phase 1/2).
- Evaluating Seqera Wave/Fusion or EFS (premature per `00_scope_and_acceptance.md:22`; consider only if S3 staging benchmarks demonstrate a real bottleneck).
- Migrating `bin/append_geneid_to_prodigal_gff.py` (currently a 4-line pass-through) or unused `--export_graph`/`--export_dict` CLI flags in `bin/edgelist_to_clusters.py`.

---

## 5. Reference Database and Custom Tool Packaging Inventory

### 5.1 Reference Databases and Resources (Strictly Derived from Repository Evidence)

No GTDB-Tk packages, GTDB taxonomy/metadata tables, Kraken2, Bracken, MetaPhlAn, or HUMAnN databases are used by this pipeline.

| Resource | Consuming Processes | Version & Format in Repo | Config Param | Expected Directory / File Structure | Current Staging / Access | Observed Size in Repo | Temp Storage Implications | Unknowns Requiring User Verification |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **KOfam HMM DB** | `VERIFY_KOFAM_DB`, `KOFAM_SCAN` (`build`, `all`) | **Unpinned** (runtime download from `genome.jp/ftp/db/kofam/{profiles.tar.gz,ko_list.gz}` in `bin/tethys-download-kofam-db.py:4-5`). Plaintext HMMER3 `.hmm` files + `.hal` lists + TSV `ko_list`. | `params.kofam_db` (default: `${projectDir}/databases/kofam`) | `<db>/profiles/*.hmm` (+ `.hal` lists), `<db>/ko_list` (optional local `.stub`) | **Raw `String?`** (unstaged); mutated/downloaded in place; head-node `new File` check. **BLOCKER (B5).** | Tracked repo: **none**. Untracked local `databases/kofam/`: `ko_list.gz` = 890.5 KB, `ko_list` = 2.81 MB, `.stub` = 0 B; `profiles/` **absent**. | Full KOfam `profiles/` expands to >20,000 `.hmm` files (commonly multi-GB on disk; exact size not in repo) plus `exec_annotation` `./tmp/` scratch per task. | Exact KOfam release date/version, compressed `profiles.tar.gz` and extracted `profiles/` sizes, whether `kofamscan` (`exec_annotation`) needs `prokaryote.hal`/`eukaryote.hal`, and whether an existing S3 copy exists. |
| **CheckM2 DIAMOND DB** | `VERIFY_CHECKM2_DB`, `CHECKM2` (`build`, `all` when `!skip_checkm2`) | **Unpinned** (downloaded by `checkm2==1.0.1` via `checkm2 database --download`). DIAMOND `.dmnd` binary DB. | `params.checkm2_db` (or host env `CHECKM2DB`, default `${projectDir}/databases/checkm2`) | `<db>/CheckM2_database/*.dmnd` | **Raw `String?`** + `env('CHECKM2DB')` + `file(...).toString()` (strips `s3://`); unstaged. **BLOCKER (B6).** | Tracked repo: **none**. Untracked local `databases/checkm2/CheckM2_database/`: **empty** (no `.dmnd`). | Single `.dmnd` file staged once into `CHECKM2` task + DIAMOND temporary files in task scratch. | Exact `.dmnd` filename/version, compressed/extracted sizes, and whether CheckM2 is required for AWS validation (`--skip_checkm2` is `false` by default, `true` in `examples/mini/params.json` and `TUTORIAL.md`). |
| **KEGG Pathway Profiler DB** | `TETHYS_INDEX` (copied into `index/database/pathway_to_data.pkl.gz`), then `PROFILE_FUNC` via staged index | Optional gzipped Python pickle (`*.pkl.gz`). Default fallback: `kegg_pathway_profiler/data/database.pkl.gz` from `kegg-pathway-profiler==2024.10.16`, else online `build-pathway-database.py --download` (`bin/tethys-index.py:38-40,181-191`). | `params.pathway_db` (default: `null`) | Single `.pkl.gz` file containing dict with `ko_to_nodes` per pathway | **Raw `String?`** passed to `shutil.copy()` (unstaged). **BLOCKER (B7).** | **Not present in repo** (nor in local `.conda/`). | Small pickle copied into `index/database/`; if online fallback triggers without `--no_intermediate_files`, writes intermediate downloads into `index/`. | Whether `kegg-pathway-profiler==2024.10.16` bundles `data/database.pkl.gz` inside the built `tethys` container, its size, and whether a custom `--pathway_db` file is used in production. |
| **User Reference Genome Assemblies** | `CLUSTER_SKANI`, `PRODIGAL_PYRO`, `BUILD_MANIFEST`, `TETHYS_INDEX` (`sylph sketch`) | User-provided uncompressed FASTA (`*.fna`, `*.fa`, `*.fasta`) | `params.genomes_dir` | Flat or nested directory; unique basenames and extension-stripped IDs required (`bin/tethys-build-manifest.py:24-38`) | Staged `Path` in `CLUSTER_SKANI` & `PRODIGAL_PYRO`; **raw unstaged `String`** in `BUILD_MANIFEST` → `TETHYS_INDEX`. **BLOCKER (B4).** | Tracked fixture: `examples/mini/genomes/sampleA.fna` = **22 B** (12 bp). (Untracked `results/build/prodigal/` shows 452 `MGYG*` genomes = 1.5 GB derived CDS/FAA/GFF.) | All genomes staged simultaneously into `CLUSTER_SKANI` and (after fix) `TETHYS_INDEX`. | Target genome count, total FASTA size, and whether GTDB/UHGG/study MAGs are the production input. |
| **Built Tethys Index** | Emitted by `TETHYS_INDEX`; consumed by `PROFILE_TAX`, `PROFILE_FUNC`, `MERGE_ARTIFACTS` | Custom multi-component index (`salmon_index/` [15 files], `database/genomes.syldb`, `database/{gene,genome,pathway}_to_data.pkl.gz`, `config.json`, `md5hashes.json`) | `params.index_dir` (for `profile` / `merge` modes) | Directory structure verified by `tethys/index.py:138-151` and `tethys/profile_taxonomy.py:38-41` | Staged `Path` (`stageAs index_dir, 'index'`), **except** `main.nf:220` drops `s3://` in `index_revision`. **BLOCKER (B8).** | **Not present in repo.** (`TUTORIAL.md:344-346` estimates 20–40 GB disk for mock runs to 100s of GB for large gut catalogs.) | Staged in full into **every** `PROFILE_TAX`, `PROFILE_FUNC`, and `MERGE_ARTIFACTS` container (`MERGE_ARTIFACTS` only reads `config.json`!). | Actual size of built `index/` (`salmon_index/` + `genomes.syldb` + pickles) for both the validation fixture and production catalogs. |

### 5.2 Custom Tool Packaging & Container Compatibility Summary

| Image Group | Processes | Core Bioinformatics & Custom Tools | Packaging Gaps for AWS Batch | Architecture Compatibility |
| --- | --- | --- | --- | --- |
| **`build`** (`Dockerfile.build` + `envs/build.yml`) | `CLUSTER_SKANI`, `PRODIGAL_PYRO`, `VERIFY_KOFAM_DB`, `KOFAM_SCAN`, `CONCAT_KOFAM`, `BUILD_MANIFEST` | `python=3.10.*`, `pyrodigal=3.6.3`, `skani=0.2.1`, `hmmer=3.4`, `pyhmmer=0.10.12`, `kofamscan=1.3.0`, `samtools>=1.17,<1.20`, `pandas=2.1.4`, `numpy=1.26.4`, `networkx=3.2.1`, `click=8.1.7`, `biopython=1.83`, pip `pykofamsearch==2025.9.5`; custom `bin/` scripts | Missing `bin/` scripts, `awscli`, `procps` (`ps`), and ECR push/pinning. | **`linux/amd64` (`x86_64`) required** (`kofamscan=1.3.0` + `skani=0.2.1` exact pins lack verified `linux-aarch64` parity). |
| **`tethys`** (`Dockerfile.tethys` + `envs/tethys.yml`) | `TETHYS_PREPROCESS`, `TETHYS_INDEX`, `PROFILE_TAX`, `PROFILE_FUNC`, `MERGE_ARTIFACTS` | `python=3.10.*`, `salmon>=1.10,<1.11`, `sylph>=0.7,<0.8`, `samtools>=1.17,<1.20`, `pyfastx>=0.8,<1.0`, `pandas>=2.1,<2.2`, `numpy>=1.26,<1.27`, `pyarrow>=14,<15`, `fastparquet`, `xarray`, `h5netcdf`, `tqdm`, pip `pyexeggutor==2025.2.19`, `kegg-pathway-profiler==2024.10.16`; custom `bin/tethys-*.py` + `tethys/` package | Missing `bin/` scripts, `tethys/` package + `PYTHONPATH`, `awscli`, `procps` (`ps`), and ECR push/pinning. | **`linux/amd64` (`x86_64`) required** (`salmon 1.10.x` + `sylph 0.7.x` pinned bioconda builds). |
| **`checkm2`** (`Dockerfile.checkm2` + `envs/checkm2.yml`) | `VERIFY_CHECKM2_DB`, `CHECKM2` | `python=3.9.*`, `diamond>=2.1,<2.2`, `pandas=2.1.4`, `numpy=1.26.4`, pip `checkm2==1.0.1` (pulls TensorFlow, LightGBM, scikit-learn, SciPy) | Missing `awscli`, `procps` (`ps`), ECR push/pinning; unpinned transitive ML deps in pip. | **`linux/amd64` (`x86_64`) required** (`checkm2==1.0.1` + Python 3.9 TensorFlow). |

---

## 6. Process Resource & EC2 Schedulable-Capacity Matrix

### 6.1 Configured vs. Observed Resource Requests

- **Dynamic closures / retry escalation:** None exist in `nextflow.config` or `modules/*.nf` (`KOFAM_SCAN` computes `Math.min(2, params.threads)` statically at config evaluation; `CHECKM2`'s `maxRetries 2` retries with identical resources).
- **Observed consumption:** **Not recorded in repository** (zero trace/report files committed). All values below are **configured requests** (`nextflow.config:32-43` with default `params.threads = 8`) or **Nextflow `awsbatch` defaults** (`1 vCPU / 1024 MiB`) when omitted.
- **AWS Batch EC2 schedulable-memory rule:** Nextflow `1.GB` = `1,024 MiB`. AWS Batch enforces `MEMORY` as a hard Docker cgroup limit in MiB, and EC2 instances expose **less** schedulable RAM than nominal RAM due to Linux kernel + ECS agent overhead (e.g., ~7,600–7,950 MiB schedulable on 8 GiB instances; ~15,400–15,800 MiB on 16 GiB instances; ~30,500–31,200 MiB on 32 GiB instances). **Nextflow's `disk` directive does NOT provision EC2 EBS storage.**

| Process | Configured CPUs | Configured Memory (AWS Batch MiB) | Configured Time | Retry Policy | Scratch / Temp Storage Profile | Smallest Compatible x86_64 EC2 Instance (at current config) | EC2 Scheduling / Capacity Risks |
| --- | :---: | :---: | :---: | :---: | --- | --- | --- |
| `VERIFY_KOFAM_DB` | *unset* → **1** | *unset* → **1,024 MiB** | *unset* | *unset* | Current: downloads/unpacks multi-GB KOfam DB in scratch. After B5 fix: minimal metadata check. | `m6i.large` / `c6i.large` (2 vCPU, 4–8 GiB) | **No timeout**; if runtime download remains enabled, 1 GB RAM is fine for `curl`/`tar` but wastes EBS + network + dies on container exit. |
| `CLUSTER_SKANI` | `params.threads` (**8**) | `8.GB` (**8,192 MiB**) | `12h` | *unset* | All input genome FASTAs staged + `skani_output.tsv` + cluster TSVs. | **`c6i.2xlarge` (8 vCPU, 16 GiB)** or `m6i.2xlarge` (8 vCPU, 32 GiB) | `8,192 MiB` exceeds 8 GiB instance schedulable RAM (also needs 8 vCPUs, so 16 GiB `c*.2xlarge` is already minimum for 8 vCPU). |
| `PRODIGAL_PYRO` | `params.threads` (**8**) | `8.GB` (**8,192 MiB**) | *unset* | *unset* | 1 genome FASTA + `.faa`/`.ffn`/`.gff` (few MB per genome). | **`c6i.2xlarge` (8 vCPU, 16 GiB)** | **No timeout**; 8 vCPU + 8,192 MiB is likely over-provisioned for single-genome Pyrodigal (measure on real genomes before tuning). |
| `KOFAM_SCAN` | `kofam_cpus ?: min(2, threads)` (**2**) | `8.GB` (**8,192 MiB**) | *unset* | *unset* | 1 `.faa` + staged KOfam DB (archive + unpacked `profiles/` if archived) + `exec_annotation` `./tmp/` + `.kofam.tsv` (~2–15 MB observed locally). | **`m6i.xlarge` (4 vCPU, 16 GiB)** or **`r6i.large` (2 vCPU, 16 GiB)** | **Schedulable-RAM trap:** `2 vCPU, 8,192 MiB` **cannot fit** on 8 GiB `m6i.large` (2 vCPU, ~7.6–7.9 GiB schedulable) or `c6i.xlarge` (4 vCPU, 8 GiB)! Forces 16 GiB instance (or reduce `8.GB` → `7.GB` if observed RSS allows). **No timeout.** |
| `CONCAT_KOFAM` | **2** | `2.GB` (**2,048 MiB**) | *unset* | *unset* | All `.kofam.tsv` files staged + `annotations.tsv.gz`. | `c6i.large` (2 vCPU, 4 GiB) or `m6i.large` (2 vCPU, 8 GiB) | Fits comfortably; **no timeout**. |
| `BUILD_MANIFEST` | **1** | `2.GB` (**2,048 MiB**) | *unset* | *unset* | All `.ffn` files staged + `genome_clusters.tsv` + `manifest.tsv`. | `c6i.large` (2 vCPU, 4 GiB) or `m6i.large` (2 vCPU, 8 GiB) | Fits comfortably; **no timeout**. |
| `TETHYS_PREPROCESS` | **4** | `8.GB` (**8,192 MiB**) | *unset* | *unset* | `manifest.tsv`, `annotations.tsv.gz`, **all `.ffn` files (after B3 fix)** + `cds.fasta.gz`, `feature_mapping.tsv.gz`, `genomes.tsv.gz`. | **`m6i.xlarge` (4 vCPU, 16 GiB)** or `c6i.2xlarge` (8 vCPU, 16 GiB) | **Schedulable-RAM trap:** `4 vCPU, 8,192 MiB` **cannot fit** on 8 GiB `c6i.xlarge`! Forces 16 GiB instance. **No timeout.** Also holds `gene_to_features` dict in Python RAM (scales with catalog size). |
| `TETHYS_INDEX` | `params.threads` (**8**) | `16.GB` (**16,384 MiB**) | `24h` | *unset* | `preprocess/` + **all genome FASTAs (after B4 fix)** + optional `pathway_db` + built `salmon_index/` + `genomes.syldb` + pickles. **Peak build-phase disk & RAM.** | **`m6i.2xlarge` (8 vCPU, 32 GiB)** or `c6i.4xlarge` (16 vCPU, 32 GiB) | **Major schedulable-RAM trap:** `8 vCPU, 16,384 MiB` **cannot fit** on 16 GiB `c6i.2xlarge` (~15.4–15.8 GiB schedulable)! Requires a **32 GiB** instance (`m*.2xlarge`), or `RUNNABLE` deadlock if CE only permits `c*.2xlarge` / ≤16 GiB nodes! Also large catalogs may exceed 16 GB RAM (`TUTORIAL.md:346`). |
| `VERIFY_CHECKM2_DB` | *unset* → **1** | *unset* → **1,024 MiB** | *unset* | *unset* | Current: downloads ~1.7–3 GB `.dmnd` in scratch. After B6 fix: minimal validation. | `c6i.large` / `m6i.large` | **No timeout**; ephemeral download broken (B6). |
| `CHECKM2` | *unset* → **1** | *unset* → **1,024 MiB** | *unset* | `retry` (`maxRetries 2`) | All `.faa` files + staged `.dmnd` DB (~3 GB) + DIAMOND temp + output dir. | **UNSCHEDULABLE / GUARANTEED OOM at 1,024 MiB** (typically needs ~8–16 GB RAM → `m6i.xlarge` or `m6i.2xlarge` once configured) | **CONFIRMED BLOCKER (B9):** 1,024 MiB hard limit will OOM-kill DIAMOND/TensorFlow. **No timeout**; static retries do not increase RAM. |
| `PROFILE_TAX` | `params.threads` (**8**) | `8.GB` (**8,192 MiB**) | *unset* | *unset* | Staged paired FASTQs + full `index/` (only reads `genomes.syldb` & `genome_to_data.pkl.gz`, but entire `index/` incl. `salmon_index/` is staged!) + `reads.sylsp` + `sylph_profile.tsv.gz` + Parquets. | **`c6i.2xlarge` (8 vCPU, 16 GiB)** or `m6i.2xlarge` (8 vCPU, 32 GiB) | Stages entire `index/` including unused `salmon_index/` onto EBS. **No timeout.** |
| `PROFILE_FUNC` | `params.threads` (**8**) | `12.GB` (**12,288 MiB**) | *unset* | *unset* | Staged paired FASTQs + full `index/` + **`profiling/sample/intermediate/mapped.sam` (UNCOMPRESSED SAM!)** + `quant.sf` + Parquets. **Peak profiling-phase EBS disk.** | **`c6i.2xlarge` (8 vCPU, 16 GiB)** or `m6i.2xlarge` (8 vCPU, 32 GiB) | `12,288 MiB` fits comfortably on 16 GiB `c6i.2xlarge` (~15.4 GiB schedulable), **provided** EBS root volume accommodates `index/` + FASTQs + uncompressed `mapped.sam` (R3). **No timeout.** |
| `MERGE_ARTIFACTS` | **4** | `6.GB` (**6,144 MiB**) | *unset* | *unset* | All per-sample tax & func Parquet outputs + full `index/` (only reads `config.json`!) + output `.nc` files. | `c6i.xlarge` (4 vCPU, 8 GiB) or `m6i.xlarge` (4 vCPU, 16 GiB) | `6,144 MiB` fits on 8 GiB `c6i.xlarge` (~7.6 GiB schedulable), though `xarray` RAM scales with sample × genome × feature count; stages entire `index/` just for `config.json`. **No timeout.** |

> **Key Sizing Insight:** Allowing `m6i` / `m6a` / `c6i` / `c6a` (up to `2xlarge`, 8 vCPU / 32 GiB) in a single Managed EC2 Compute Environment cleanly satisfies every process at its current resource config (including `TETHYS_INDEX` at `8 vCPU / 16.GB` and a properly sized `CHECKM2`), while keeping `maxvCpus = 8`–`16` for low-budget validation.

---

## 7. Existing Test Coverage, `stub:` Coverage, and Minimal Equivalence Test Plan

### 7.1 Existing Test Suite Inventory (19 Tests Total)

- **`tests/test_hardening.py` (13 unit & static source-inspection tests):**
  - Covers `tethys-build-manifest.py` dotted genome IDs, 2-column cluster TSVs, duplicate genome filename rejection, mini fixture samplesheet/glob alignment, spaces/`R1`/`R2` tags in sample IDs, and static string checks on `modules/build_manifest.nf`, `modules/tethys_index.nf`, `modules/profile_{tax,func}.nf`, `modules/concat_kofam.nf`, `main.nf`, `tethys/index.py`, `tethys/profile_{taxonomy,pathway}.py`, and `bin/tethys-merge.py`.
  - **Migration coupling:** `test_build_manifest_writes_absolute_staged_ffn_paths` (`:98-101`) asserts `Path(path).resolve()` in `modules/build_manifest.nf`, and `test_samplesheet_paths_resolve_relative_to_samplesheet` (`:142-146`) asserts literal `${samplesheet.parent}/${text}` in `main.nf` — both will need synchronized updates when fixing B3 and B8.
- **`tests/test_workflow.py` (6 Nextflow 26.04.4 integration tests with mocked scripts):**
  - Covers multi-sample `--mode profile` (2 samples: `case A`, `case B`) + `--mode merge` (with/without `--index_dir` and `-resume`), `-resume` sample subsetting & `index_revision` cache invalidation, real `tethys-merge.py` Parquet→NetCDF merge on 2 samples (`.case`, `sample=legacy`) including missing-table failure, duplicate/empty samplesheet rejection, and `VERIFY_CHECKM2_DB` → `CHECKM2` with spaces in DB path (using mocked `bin/checkm2`).
  - **What is NOT covered by automated tests:**
    - `build_phase` (`CLUSTER_SKANI`, `PRODIGAL_PYRO`, `VERIFY_KOFAM_DB`, `KOFAM_SCAN`, `CONCAT_KOFAM`, `BUILD_MANIFEST`, `TETHYS_PREPROCESS`, `TETHYS_INDEX`) has **zero** Nextflow workflow tests!
    - `--mode all` with multiple samples has **zero** automated tests.
    - `--annotation_backend pykofamsearch` vs `kofamscan` has **zero** workflow tests.
    - `--pathway_db` explicit vs default fallback has **zero** workflow tests.
    - Containerized (`-profile docker`) and cloud (`-profile awsbatch` / S3 URI) execution have **zero** tests.

### 7.2 Existing Fixtures Suitability for a Golden Baseline

- `examples/mini/` is **NOT suitable** as a scientific golden baseline:
  - `examples/mini/genomes/sampleA.fna` is 12 bp (`ATGCATGCATGC`) — Pyrodigal predicts 0 genes, Skani/Sylph cannot build 31-mer sketches, and `TETHYS_PREPROCESS` fails (`None of the CDS identifiers had protein representatives in --annotations`).
  - `examples/mini/reads/sampleA_R{1,2}.fastq.gz` contain 1 read of 8 bp (`ACGTACGT`) and only 1 sample (`sampleA`), failing to exercise multi-sample merging or real alignment.
- `TUTORIAL.md` documents a viable public mock community (NCBI BioProject `PRJNA747117` assemblies + subsampled Illumina reads), and `examples/README.md` suggests 2 small NCBI RefSeq bacterial genomes (`GCF_000005845.2`, `GCF_000006945.2`) + subsampled paired reads.

### 7.3 `stub:` Coverage Audit (Critical `-stub-run` Risk)

- **Explicit Nextflow `stub:` blocks:** **0 of 13 processes** define a `stub:` block!
- `VERIFY_KOFAM_DB` (`:22-32`) and `KOFAM_SCAN` (`:27-36`) implement an ad-hoc head-node `new File("${dbDir}/.stub").exists()` hack inside `script:`, which is **not** a Nextflow `stub:` block and does not work on S3.
- **Documented Nextflow behavior (`-stub-run` fallback risk):** Per official Nextflow documentation, when `-stub-run` is passed and a process has no `stub:` block, Nextflow **silently falls back to executing the full `script:` block**. Running `nextflow run . -profile awsbatch -stub-run` against this repository will launch real AWS Batch EC2 jobs and execute full tools (and attempt full database downloads), incurring unintended AWS charges.

### 7.4 Minimal Equivalence Test Plan (Strictly for Portability & Functional Equivalence)

1. **Pre-migration Golden Baseline (Local Docker on `pre-aws-baseline` or post-Dockerfile rebuild on `linux/amd64`):**
   - Construct a tiny, real, deterministic **2-genome, 2-sample** golden fixture (e.g., 2 small bacterial genomes or 2 small gene-rich contigs/sub-genomes ~100–500 kb each, and 2 paired-end FASTQ samples with ~5,000–20,000 read pairs each — including one `sample_id` with a space or punctuation allowed by `README.md` — plus a small KOfam subset or real KOfam DB and pinned `pathway_db`). Keep uncompressed size <50 MB so local and AWS runs finish in minutes and cost <$5.
   - Run local `-profile conda,mac` (or `-profile docker,mac` with `--platform linux/amd64`) for:
     - Case 1: `--mode all --skip_checkm2` (2 genomes, 2 samples).
     - Case 2: `--mode profile` reusing the built `index_dir` (2 samples) + `-resume` verifying 100% cache hits.
     - Case 3: `--mode merge` standalone on published outputs.
     - Case 4 (if CheckM2 is in production scope): `--mode build` with `--skip_checkm2 false` on the 2 genomes.
   - Record golden artifacts: `genome_clusters.tsv`, `representatives.tsv`, `annotations.tsv.gz`, `index/config.json`, per-sample taxonomy & pathway Parquet tables, and all merged `artifacts/*.nc` files.
2. **Automated Local Portability Unit/Workflow Tests (No AWS Cost):**
   - Add Nextflow tests (in `tests/test_workflow.py` or a companion test file) exercising:
     - `build_phase` → `profile_phase` → `merge_phase` (`--mode all`) with **2 genomes and 2 samples** using mocked tools, verifying no shared-workdir path leaks (`BUILD_MANIFEST` → `TETHYS_PREPROCESS` → `TETHYS_INDEX` work when upstream work dirs are isolated/unreadable).
     - `S3Path` / URI string-handling unit checks (preserving `s3://` scheme and stripping trailing `/`).
     - Config resolution check (`nextflow config -profile awsbatch`) confirming all 13 processes have non-default `cpus`, `memory`, `time`, immutable registry container URIs, `conda.enabled == false`, and `executor == 'awsbatch'`.
3. **AWS Batch Equivalence Validation (Staged Within `$50` Dev Authorization):**
   - Run the exact same 2-genome, 2-sample golden fixture with `-profile awsbatch` (On-Demand, `maxvCpus=8`–`16`, S3 inputs/refs/work/outputs), verify scale-to-zero (`desiredvCpus=0`, 0 running EC2 instances), then run `-resume` to confirm cache hits without recomputation.
   - Compare AWS Batch outputs against local baseline:
     - Exact match on sample IDs, genome IDs, cluster IDs, NetCDF dimensions/coordinates, KO annotation gene-to-feature sets, and `index/config.json` counts.
     - Pre-agreed numeric tolerances (e.g., `atol=1e-5, rtol=1e-4`) on floating-point `TPM`, `NumReads`, and Sylph abundance estimates (accounting for Salmon EM thread-order nondeterminism).
   - Re-run local `-profile conda` and `-profile docker` tests to verify zero regression on existing profiles.

---

## 8. Proposed Minimal Change Set

### Scope Classification: **C — Cross-module or cross-workflow changes**

**Justification:** Configuration alone (Class A) cannot resolve hardcoded head-node `${projectDir}` script/package invocations, missing `awscli`/`procps`/`bin/`/`tethys/` in Docker images, `S3Path.toString()` scheme stripping in `main.nf`, or unstaged cross-process paths. Nor are changes isolated to independent modules (Class B), because fixing `BUILD_MANIFEST` → `TETHYS_PREPROCESS` → `TETHYS_INDEX` (coupled to `PROFILE_TAX`'s `genomefilepath_to_genomeid` lookup) and `VERIFY_*_DB` → `KOFAM_SCAN`/`CHECKM2` requires coordinated channel-signature and input-staging changes across `main.nf` and 11 modules. However, the existing DSL2 decomposition, tool stack, scientific parameters, and S3-compatible `publishDir` design remain intact (not Class D).

| Change Group | Affected Files | Addresses | Dependencies | Regression Risk | Verification Method |
| --- | --- | --- | --- | --- | --- |
| **1. Container packaging & runtime utilities** | `docker/Dockerfile.build`, `docker/Dockerfile.tethys`, `docker/Dockerfile.checkm2` | B1, B2, R7, R8 | None (build `--platform linux/amd64`) | **Low** (local Conda unaffected; local Docker images gain `bin/`, `tethys/`, `procps`, `awscli`) | `docker buildx build --platform linux/amd64`; inspect `ps`, `aws --version`, `python -c "import tethys"`, `kegg_pathway_profiler` DB presence, and local `-profile docker` run. |
| **2. Portable script & `PYTHONPATH` resolution** | `modules/cluster_skani.nf`, `prodigal_pyro.nf`, `verify_kofam_db.nf`, `build_manifest.nf`, `tethys_preprocess.nf`, `tethys_index.nf`, `profile_tax.nf`, `profile_func.nf`, `merge_artifacts.nf` | B1 | Change 1 (`TETHYS_APP_DIR=/opt/tethys`) | **Low** if `${TETHYS_APP_DIR:-${projectDir}}` fallback is used | `python -m unittest discover -s tests -v` (verifies `test_workflow.py` mock scripts), plus local Docker & AWS Batch runs. |
| **3. Explicit `.ffn` & genome FASTA staging across build chain** | `main.nf`, `modules/tethys_preprocess.nf`, `modules/tethys_index.nf` (and minimal provenance URI fix in `main.nf:176`) | B3, B4 | Change 2 | **Medium–High** (must preserve `genomes.syldb` ↔ `genome_to_data.pkl.gz` filepath key equality for `PROFILE_TAX`!) | Mocked 2-genome/2-sample `--mode all` workflow test + golden baseline comparison of `PROFILE_TAX` & `PROFILE_FUNC` Parquet/NetCDF outputs. |
| **4. Pre-staged read-only reference DB inputs (`kofam_db`, `checkm2_db`, `pathway_db`)** | `main.nf`, `modules/verify_kofam_db.nf`, `modules/kofam_scan.nf`, `modules/verify_checkm2_db.nf`, `modules/checkm2.nf`, `modules/tethys_index.nf` | B5, B6, B7, R4 | Change 2; user pre-staged S3 DBs | **Medium** (must preserve local auto-download and `--checkm2_db`/`$CHECKM2DB` UX when not on `awsbatch`) | Existing local Conda/Docker tests, updated `test_workflow.py` CheckM2 test, and AWS Batch test with S3 KOfam archive + optional CheckM2/pathway DB. |
| **5. S3 URI-safe path handling in `main.nf`** | `main.nf` (`resolveSamplesheetFile`, `index_revision`, trailing-slash normalization for `genomes_dir`/`outdir`) | B8, R2 | None | **Low** (must preserve local relative paths with spaces) | Unit tests for local + `s3://` URIs (including trailing `/` and relative samplesheet entries); S3 `--mode profile`/`--mode merge`/`-resume` smoke test. |
| **6. AWS Batch profile, complete process resources, timeouts, and retries** | `nextflow.config`, new `conf/awsbatch.config` | B2, B9, R5, R6, R10, R11 | Change 1 (pushed ECR image URIs/digests) | **Low** (isolated to `-profile awsbatch` plus safe defaults for omitted `CHECKM2`/`VERIFY_*_DB`) | `nextflow config -profile awsbatch` & existing profiles (`conda,mac`, `docker,linux`); AWS Batch dry/smoke validation. |
| **7. Synchronized regression tests (and optional `stub:` blocks if `-stub-run` is desired)** | `tests/test_hardening.py`, `tests/test_workflow.py` (optional `stub:` blocks in `modules/*.nf`) | Test parity for B3, B6, B8, R1, R9 | Changes 2–6 | **Low** | `python -m unittest discover -s tests -v` in CI and locally. |

---

## 9. Provisional Minimal AWS Batch Requirements

Derived strictly from observed repository requirements and the budget constraint in `docs/aws_migration/00_scope_and_acceptance.md` (**`$99` total credits; `$50` max dev/validation authorization; `$0` continuous idle compute/networking cost**). Do **not** deploy until Phase 2 fixes and open questions (Section 10) are finalized.

| Component | Provisional Minimal Specification | Repository / Cost Justification |
| --- | --- | --- |
| **CPU Architecture** | **`x86_64` (`linux/amd64`)** only | Exact pinned bioconda/pip stack (`kofamscan=1.3.0`, `salmon 1.10`, `skani=0.2.1`, `checkm2==1.0.1` + Python 3.9 TensorFlow) targets `linux-64`. Local Apple Silicon Mac builds must pass `--platform linux/amd64`. |
| **Compute Environment** | **1 Managed EC2 Compute Environment** (`minvCpus = 0`, `desiredvCpus = 0`, `maxvCpus = 8`–`16` for validation; `allocationStrategy = BEST_FIT_PROGRESSIVE`). Start with **On-Demand** for deterministic baseline validation; switch or add Spot (`SPOT_CAPACITY_OPTIMIZED`) only after baseline equivalence passes. | `minvCpus = 0` guarantees `$0` idle compute cost. `maxvCpus = 8`–`16` caps credit burn. On-Demand eliminates Spot-interruption noise during initial debugging. |
| **Allowed EC2 Instance Types** | Diversified current-gen `x86_64` families matching observed vCPU:RAM ratios: `c6i`, `c6a`, `m6i`, `m6a` (sizes `large` through `2xlarge`, up to 8 vCPU / 32 GiB). | `m6i.2xlarge` / `m6a.2xlarge` (8 vCPU, 32 GiB, ~30.5 GiB schedulable) is required to schedule `TETHYS_INDEX` (`8 vCPU, 16.GB = 16,384 MiB`) and `CHECKM2` (~16 GB) without `RUNNABLE` deadlock; `c6i.2xlarge` (8 vCPU, 16 GiB) fits `CLUSTER_SKANI`, `PRODIGAL_PYRO`, `PROFILE_TAX`, `PROFILE_FUNC` (`12.GB`). |
| **Job Queue** | **1 Job Queue** attached to the single Compute Environment, with `jobStateTimeLimitActions` configured to auto-cancel jobs stuck in `RUNNABLE` (e.g., after 20–30 min). | Simplest queue layout; prevents silent indefinite hangs and wasted debugging cycles. |
| **AMI & Launch Template EBS Scratch** | **Default AWS ECS-Optimized Amazon Linux (x86_64) AMI** (no custom AMI needed once `awscli` is inside all 3 containers) + **Launch Template** provisioning an encrypted **`gp3` EBS** volume (provisional **100 GB** for mini validation; production size TBD after measuring `index/` + `mapped.sam` × concurrent tasks per node). | Nextflow `disk` directive is ignored on EC2. Default ECS AMI root volume (~30 GB) is too small for 3 bioinformatics Docker images (~5–10 GB combined) + staged KOfam/CheckM2/Tethys index + uncompressed `PROFILE_FUNC` `mapped.sam` scratch. |
| **S3 Storage Layout** | **1 encrypted S3 bucket** (same region as Batch & ECR; Block Public Access enabled) with prefixes: `inputs/`, `refs/` (read-only KOfam archive, CheckM2 `.dmnd`, optional `pathway_db`), `work/<run-id>/`, `results/<run-id>/`. Lifecycle rule to expire `work/` after validation window (e.g., 7–14 days) and abort incomplete multipart uploads (1–3 days). | Required by `awsbatch` (`workDir = 's3://...'`); standard S3 staging incurs `$0` fixed idle networking fee (unlike EFS/NAT/Interface Endpoints). |
| **Container Registry & Auth** | **Amazon ECR (private)**, 3 repositories (`tethys-nf-build`, `tethys-nf-tethys`, `tethys-nf-checkm2`), same region as Batch, immutable tags / digest references, lifecycle policy retaining only recent images. Auth via EC2 Instance Role (`AmazonEC2ContainerRegistryReadOnly` scoped to the 3 repos). | Avoids Docker Hub rate limits, eliminates public exposure of custom containers, keeps image pulls inside the same region. |
| **Networking (Zero Idle Cost)** | **Existing/default VPC public subnets** with auto-assign public IP enabled on Launch Template, **Security Group with zero inbound rules** and outbound HTTPS (`443`) for ECR/S3/CloudWatch APIs (plus free **S3 Gateway Endpoint** if desired). **Do NOT provision a NAT Gateway or Interface VPC Endpoints** under the `$0` continuous idle cost / `$99` credit budget (NAT Gateway ~$32/mo; Interface Endpoints ~$7/mo each). | Satisfies `$0` continuous idle networking cost while allowing EC2 workers to pull ECR images, reach S3, and emit CloudWatch Logs with zero inbound network exposure. |
| **IAM Roles (Least Privilege)** | 1. **Launch/Driver principal** (local IAM user/SSO role or ephemeral EC2 driver role): `batch:SubmitJob`, `Describe*`, `TerminateJob`, `RegisterJobDefinition`, `DeregisterJobDefinition`, `ListJobs`, `iam:PassRole` (scoped to Task Role), `s3:*` on the single pipeline bucket.<br>2. **AWS Batch Service-Linked Role** (`AWSServiceRoleForBatch`).<br>3. **EC2 Instance Role**: `AmazonEC2ContainerServiceforEC2Role` (ECS/ECR/CloudWatch Logs).<br>4. **Batch Job/Task Role (`aws.batch.jobRole`)**: S3 `GetObject`/`ListBucket` on `inputs/` & `refs/`, S3 `GetObject`/`PutObject`/`DeleteObject`/`ListBucket` on `work/` & `results/`. | Separates launch permissions from container task permissions; no static AWS keys embedded in containers or repo. |
| **Nextflow Driver (Head Node)** | For validation runs (<1–2 hr): run `nextflow` (26.04.4) directly from local workstation (or a tiny `t3.small` On-Demand EC2 instance stopped immediately after completion). | Zero continuous idle driver cost; preserves `.nextflow/cache` locally for `-resume` testing. |
| **Observability & Cost Guardrails** | CloudWatch Logs group (`/aws/batch/job`) with 14–30 day retention; AWS Budgets alerts (noting billing updates are delayed, not a hard stop); resource tags (`Project=tethys-nf`, `Env=validation`). | Keeps log storage near `$0` and tracks spend against the `$50` validation cap. |

---

## 10. Open Questions and Unresolved Decisions

The following items cannot be determined from repository evidence and require user verification before Phase 2 implementation and infrastructure provisioning:

1. **AWS Account & Region:** Target AWS Region (e.g., `us-west-2`, `us-east-1`, `ca-central-1`), AWS Account ID, and whether an existing VPC/subnets/S3 bucket/ECR registry should be reused or newly created.
2. **Target Workload Scale:** Expected production vs. validation scale:
   - Number and total size of input reference genomes (`--genomes_dir`) — and whether `--mode build` will run on AWS Batch or only `--mode profile` against a prebuilt `--index_dir`?
   - Number of metagenomic samples per run and typical paired-end FASTQ size per sample (directly determines `mapped.sam` EBS scratch sizing!).
3. **CheckM2 Requirement on AWS:** Will production/validation AWS runs use `--skip_checkm2 true` (as in `examples/mini/params.json` and `TUTORIAL.md`) or require `CHECKM2` execution? If enabled, what CheckM2 DB version/size is required, and should `CHECKM2` receive e.g. `16.GB` (or `14.GB` with `--lowmem`—note `--lowmem` is an analytical flag only if acceptable, otherwise size RAM for default mode)?
4. **KOfam DB Staging Strategy & Version:** What exact KOfam release (`profiles.tar.gz` + `ko_list`) should be frozen on S3? Is pre-archiving `profiles.tar.gz` + `ko_list` on S3 (extracting into container scratch per `KOFAM_SCAN` task) acceptable as the initial minimal design, avoiding EFS idle/throughput complexity unless large genome counts prove it too slow?
5. **`pathway_db` Source:** Does the built `tethys` container (`kegg-pathway-profiler==2024.10.16`) bundle `data/database.pkl.gz`, or do you supply a custom `--pathway_db` file (and its version/size)?
6. **Network Isolation / Compliance Constraints:** Are inputs public/non-sensitive (allowing public-subnet EC2 workers with zero inbound ports to meet the `$0` continuous idle cost requirement), or do data-governance policies mandate private subnets + NAT/VPC Endpoints (which conflict with `$0` idle networking cost)?
7. **Driver Host Strategy:** For validation runs, do you prefer launching Nextflow from your macOS workstation (`nextflow 26.04.4`) or from an on-demand EC2 driver instance stopped between runs?
8. **IaC Tooling Preference:** When provisioning minimal Batch infrastructure in a later phase, do you prefer CloudFormation, Terraform, or manual/AWS CLI setup?
9. **Golden Validation Dataset Selection:** Which concrete 2-genome, 2-sample dataset (e.g., 2 small NCBI RefSeq genomes + subsampled PRJNA747117 mock reads) should serve as the canonical local-vs-AWS functional equivalence baseline?
10. **Container Build Environment:** Can you run `docker buildx build --platform linux/amd64` locally on Apple Silicon (via Docker Desktop / Colima / OrbStack QEMU emulation), or would you prefer building `linux/amd64` images via GitHub Actions / a temporary `x86_64` EC2 instance?

---

## 11. Official Documentation References

All version-dependent Nextflow 26.04 and AWS Batch behaviors cited in this audit were verified against official Nextflow / Seqera and AWS documentation:

1. **Nextflow AWS Batch Executor & Configuration (`nf-amazon`, `workDir`, `cliPath`, `volumes`, `jobRole`, `maxParallelTransfers`):**  
   - https://www.nextflow.io/docs/latest/aws.html  
   - https://www.nextflow.io/docs/latest/executor.html#aws-batch  
   - https://www.nextflow.io/docs/latest/reference/config.html#aws
2. **Nextflow Spot Instance Retry Behavior (`aws.batch.maxSpotAttempts` default `0` since 24.10+):**  
   - https://www.nextflow.io/docs/latest/updating-spot-retries.html
3. **Nextflow Static Typing, Typed Processes, and Typed Workflows (`nextflow.enable.types = true`, `Channel<V>` vs `Value<V>` in 26.04):**  
   - https://www.nextflow.io/docs/latest/typed-workflows.html  
   - https://www.nextflow.io/docs/latest/typed-processes.html  
   - https://www.nextflow.io/docs/latest/reference/stdlib-types.html
4. **Nextflow Caching, `-resume`, `cache = 'lenient'`, and `stub:` Fallback Semantics (`-stub-run`):**  
   - https://www.nextflow.io/docs/latest/cache-and-resume.html  
   - https://www.nextflow.io/docs/latest/process.html#stub  
   - https://www.nextflow.io/docs/latest/reference/process.html#disk (noting `disk` is ignored on AWS Batch EC2)
5. **Nextflow `nf-amazon` `S3Path` / `toUriString()` and `AwsBatchTaskHandler` Defaults (`1 vCPU`, `1024 MiB`):**  
   - https://github.com/nextflow-io/nextflow/tree/master/plugins/nf-amazon
6. **AWS Batch EC2 Memory Management & Schedulable Memory Overhead:**  
   - https://docs.aws.amazon.com/batch/latest/userguide/memory-management.html
7. **AWS Batch Job Timeouts (`attemptDurationSeconds`, 60s minimum, `SIGTERM`→30s→`SIGKILL`, no auto-retry on timeout):**  
   - https://docs.aws.amazon.com/batch/latest/userguide/job_timeouts.html
8. **AWS Batch Troubleshooting `RUNNABLE` Jobs & `jobStateTimeLimitActions`:**  
   - https://docs.aws.amazon.com/batch/latest/userguide/job_stuck_in_runnable.html
9. **AWS Batch Best Practices (Compute Environments, Spot Allocation, ECS-Optimized AMIs):**  
   - https://docs.aws.amazon.com/batch/latest/userguide/best-practices.html
10. **AWS Batch Pricing & AWS Budgets Best Practices (Billing Delay Caveat):**  
    - https://aws.amazon.com/batch/pricing/  
    - https://docs.aws.amazon.com/cost-management/latest/userguide/budgets-best-practices.html

## 12. Owner Answers to Open Questions

1. **AWS Account & Region:**
   - **Target region:** `us-west-2` (keep all S3, ECR, and AWS Batch resources in this single region; `us-east-1` is acceptable only if required by an existing resource, never mix regions).
   - **Resource reuse & security:** Create a new S3 bucket and required ECR repository(ies) via IaC, and reuse the account's **Default VPC** with a dedicated zero-inbound-port Security Group plus a free **S3 Gateway VPC Endpoint**. Do **not** hardcode the 12-digit AWS Account ID in Git-tracked files; parameterize it via environment variable / CloudFormation `AWS::AccountId` / untracked local config.

2. **Target Workload Scale:**
   - **Modes in scope:** **Both `--mode build` and `--mode profile`** must work on AWS Batch.
   - **Scale:** Moderate — up to a few hundred reference genomes in `--genomes_dir`, and typical `--mode profile` cohorts of ~5–50 samples at ~1–5 GB compressed paired-end FASTQ per sample.
   - **Scratch storage note:** Size Launch Template `gp3` EBS storage so uncompressed intermediate `mapped.sam` files (including concurrent tasks sharing a multi-vCPU EC2 instance) cannot exhaust disk, without changing analytical mapping parameters.

3. **CheckM2 Requirement on AWS:**
   - **Support `CHECKM2` in default mode** when enabled (do **not** introduce `--lowmem`, preserving exact analytical equivalence with `pre-aws-baseline`).
   - Size `CHECKM2` memory against **ECS-schedulable** EC2 RAM (accounting for OS/ECS overhead below nominal instance GiB) and stage a pinned CheckM2 `.dmnd` database from `s3://<bucket>/references/checkm2/`.
   - Use `--skip_checkm2 true` during cheap early validation stages (5B/5C miniature smoke runs), and validate `CHECKM2` enabled at least once during Stage 5D/5E.

4. **KOfam DB Staging Strategy & Version:**
   - **Approved:** Pre-archive a single frozen KOfam release (`profiles.tar.gz` + `ko_list`, matching the exact local baseline release/checksums) under `s3://<bucket>/references/kofam/` and extract into container-local scratch per `KOFAM_SCAN` task. Do not add EFS.

5. **`pathway_db` Source (`kegg-pathway-profiler==2024.10.16`):**
   - Inspect the repository's `Dockerfile` and config directly: if `data/database.pkl.gz` is already baked into the `tethys` image, keep that default (and forbid live runtime `--download` network calls inside Batch tasks); when an external `--pathway_db` path is supplied, ensure it stages cleanly from `s3://` as a value-channel `path` input.

6. **Network Isolation / Compliance Constraints:**
   - Inputs are **public / non-sensitive**. Public-subnet EC2 Spot workers (`minvCpus = 0`) with a zero-inbound-port Security Group and a free S3 Gateway VPC Endpoint are approved to guarantee **$0 continuous idle compute/networking cost** (no NAT Gateway, no paid Interface VPC Endpoints).

7. **Driver Host Strategy:**
   - Launch `nextflow` (`26.04.4`) directly from the **local macOS workstation** (`caffeinate -i nextflow run ...`) for all development and Stage 5A–5E validation runs ($0 driver cost). Document a stopped on-demand `t3.small` EC2 driver only as an optional note for long unattended production runs.

8. **IaC Tooling Preference:**
   - **CloudFormation** (single declarative YAML template deployed via `aws cloudformation deploy`) plus a companion AWS CLI **`emergency-shutdown.sh`** script (cancels queued/runnable jobs, terminates starting/running jobs, and verifies scale-down to 0 EC2 instances).

9. **Golden Validation Dataset Selection:**
   - Reuse and extend the repository's existing **`examples/mini/` / `TUTORIAL.md` fixture** (small RefSeq genomes + subsampled `PRJNA747117` reads), ensuring **>=2 genomes and >=2–3 distinct samples** so both `--mode build` and `--mode profile`, multi-sample value-channel reuse, and sample-ID conservation are verified end-to-end.

10. **Container Build Environment:**
    - Target explicit **`linux/amd64`** images pushed to ECR (or public GHCR if appropriate), supporting either **GitHub Actions (`ubuntu-latest` native `x86_64`)** or local macOS `docker buildx build --platform linux/amd64` (no paid EC2 build instance required).
