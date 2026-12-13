# 04 — Adversarial Review of Commits 2–6 (`pre-aws-baseline..feat/aws-batch`)

**Date:** 10 December 2026  
**Baseline Tag:** `pre-aws-baseline` (peeled commit `730b5b600edcd7ddb6c65af33b74537ae7798fab`)  
**Reviewed Branch Head:** `feat/aws-batch` (`45350547b5cc12b7c30e0fbdf5da13f213407c60`)  
**Commits Audited:**
- Commit 2 (`8d132c9`): `docker: package the frozen scientific environments for AWS Batch` (`docker/Dockerfile.awsbatch`)
- Commit 3 (`0702ea0`): `nf: preserve provider paths and stage build handoffs` (`main.nf`, `modules/build_manifest.nf`, `modules/tethys_preprocess.nf`, `modules/tethys_index.nf`, `tests/test_hardening.py`)
- Commit 4 (`0a54303`): `nf: verify and stage frozen databases for annotation and quality checks` (`main.nf`, `modules/verify_kofam_db.nf`, `modules/kofam_scan.nf`, `modules/verify_checkm2_db.nf`, `modules/checkm2.nf`, `tests/test_workflow.py`)
- Commit 5 (`39fe14f`): `nf: enable AWS Batch with bounded resources and mode preflight` (`conf/awsbatch.config`, `main.nf`, `nextflow.config`)
- Commit 6 (`4535054`): `infra: define AWS Batch stack and drain procedure` (`infra/awsbatch/stack.yaml`, `infra/awsbatch/emergency-shutdown.sh`, `README.md`)

**Excluded from implementation diff:** `docs/` and Commit 1 (`1d548d4` — `tests/test_aws_portability.py`), checked separately for tampering.  
**Controlling Specs:** [00_scope_and_acceptance.md](00_scope_and_acceptance.md), [02_aws_batch_spec.md](02_aws_batch_spec.md)

---

## Executive Verdict

**VERDICT: CHANGES REQUIRED BEFORE DEPLOYMENT / STAGE 5B PAID VALIDATION.**

- **Test tampering check:** **PASS.** `tests/test_aws_portability.py` and `docs/aws_migration/*` were committed in Commit 1 (`1d548d4`) and have **zero** modifications in Commits 2–6 (`git log -p 1d548d4..feat/aws-batch -- tests/test_aws_portability.py docs/` is empty). Updates to `tests/test_hardening.py:145` and `tests/test_workflow.py:251-348` conform to `02_aws_batch_spec.md:48-49`.
- **Core pipeline portability architecture (B1–B9) & local isolation:** Substantially faithful to the spec. All 13 process resource directives, B1 helper rewriting, B3–B7 staging contracts, zero-idle-cost compute/network layout, and `emergency-shutdown.sh`'s pagination/`STARTING`-race state machine are well structured, and baseline local profiles (`conda`, `docker`, `linux`, `mac`, default) remain well isolated.
- **Blocking / high-severity defects found:** **5 High**, **4 Medium**, and **1 Low–Medium** defect/risk groups require resolution or explicit live verification before spending AWS validation credits — most critically:
  1. `s3:ListBucket` + strict `StringLike: s3:prefix` in both `TaskRole` and `DriverPolicy` causes S3 `HeadBucket` and non-existent-key `HeadObject` checks to return **403 `AccessDenied`** instead of 200/404 (`F-01`).
  2. `ShutdownPolicy` restricts `cloudformation:DescribeStacks` to `!Ref 'AWS::StackId'` (UUID ARN), whereas `emergency-shutdown.sh` rejects StackId ARNs and calls `--stack-name <StackName>` (`F-02`).
  3. `conf/awsbatch.config` and `main.nf` omit `aws.batch.logsGroup` despite `stack.yaml` provisioning a 14-day-retention `BatchLogGroup`, silently dropping log retention unless an operator uses `README.md`'s ad-hoc `-c batch-ops.config` (`F-03`).
  4. `main.nf` lacks pre-submission existence/`glob: false` validation for `--kofam_db`, leaves double-slash trailing-slash interpolations in `--mode merge`, `--genomes_dir`, and `index_revision`, and lacks a non-empty guard on `index_revision` (`F-04`).
  5. `conf/awsbatch.config:12` misses `-stub-run=true` / `-stub=true` JCommander forms (`F-05`).
  6. The offline test suite **never actually executes `checkBatchInputs()` / `checkBatchProcesses()`** because `tests/test_aws_portability.py:2713` fails inside `Session.init()` on `-w s3://...` and passes on an overly loose regex (`G-01`).

---

## 1. Spec Reconciliation Matrix (B1–B9, R3–R11) & Tampering Audit

### 1.1 Tampering Audit of Frozen Specs and Tests

| Check | Result | Evidence |
|---|---|---|
| Baseline tag matches spec | **PASS** | `git rev-parse 'pre-aws-baseline^{commit}'` resolves to `730b5b600edcd7ddb6c65af33b74537ae7798fab`, matching `docs/aws_migration/02_aws_batch_spec.md:5`. |
| `tests/test_aws_portability.py` untouched after Commit 1 | **PASS** | `git log -p 1d548d4..feat/aws-batch -- tests/test_aws_portability.py` returned empty (0 diffs). |
| `docs/aws_migration/*` untouched after Commit 1 | **PASS** | `git diff --stat 1d548d4..feat/aws-batch -- docs/` returned empty (0 diffs). |
| `tests/test_hardening.py` edit matches §2 row 3 | **PASS** | `tests/test_hardening.py:145` replaced only obsolete literal `${samplesheet.parent}/${text}` check with `samplesheet.parent.resolve(text)`. |
| `tests/test_workflow.py` edits match §2 row 4 | **PASS** | `tests/test_workflow.py:274-347` updated direct module test for new nullable `dmnd` input and added `test_build_predicts_once_over_both_genomes` exercising production `build_phase` `faaFiles.combine(checkm2Db)`. |

### 1.2 Item-by-Item Spec Compliance (B1–B9, R3–R11)

| Spec ID | Status | Implementation Evidence | Confirmed Deviations / Risks |
|---|---|---|---|
| **B1** · helper discovery | **PASS (minor test gap)** | `conf/awsbatch.config:46-65` defines `beforeScript` exporting `TETHYS_DRIVER_BIN`, `PYTHONPATH`, and `export -f python` for all 8 cloud helpers + `tethys-download-kofam-db.py` + `tethys-info.py`. Verified offline with single-quoted/spaced `projectDir`, piped RHS (`PRODIGAL_PYRO`), `python -`, and stdin heredoc. | `tests/test_aws_portability.py:75-84` omits `VERIFY_KOFAM_DB` and single-quote/piped-RHS cases (`G-06`). |
| **B2** · registry & runtime | **PARTIAL** | `docker/Dockerfile.awsbatch:1-28` derives from `${BASE_IMAGE}`, installs standalone AWS CLI v2.17.65 + Debian wrapper tools (`bash`, `ca-certificates`, `coreutils`, `findutils`, `grep`, `gzip`, `procps`, `tar`), copies `bin/*.py` and `tethys/*.py` under `/opt/tethys`, snapshots conda/pip inventories, restores `USER ${MAMBA_USER}`. | `README.md:153-163` breaks under Buildx default OCI provenance index / `docker-container` driver; `Dockerfile.awsbatch:10` lacks AWS CLI zip hash check; line 22 probes `aws --version` as `root` before `USER ${MAMBA_USER}` (`F-07`). |
| **B3** · CDS handoff | **PASS (minor local note)** | `main.nf:208-209`, `modules/build_manifest.nf:34-52`, `modules/tethys_preprocess.nf:12-15, 25-43` stage sorted `ffn_files` under `cds/*`, write durable published `build/prodigal/<genome>.ffn` URIs in cloud manifests after verifying row count, and rewrite only column 3 in private `staged-manifest.tsv`. | `TETHYS_PREPROCESS` runs the manifest rewrite unconditionally locally too; blank lines in manifest would raise `IndexError` (`F-10`). |
| **B4** · assembly handoff | **PASS (minor local note)** | `main.nf:183-184, 210`, `modules/tethys_index.nf:11, 15, 22-46` stage assemblies under `genomes/*`, map only rows retained in `preprocess/genomes.tsv.gz` to `genomes/<basename>` in `staged-genomes.tsv` for cloud runs, and keep original locators locally. | Locally, `assemblies` are staged under `genomes/*` (`modules/tethys_index.nf:15`) despite `indexGenomes = genomeList` (`line 24`) ignoring them (`F-10`). |
| **B5** · KOfam | **PARTIAL** | `main.nf:196-204`, `modules/verify_kofam_db.nf:14-52`, `modules/kofam_scan.nf:15-16, 29, 40-44` bind `profiles.tar.gz` and `ko_list` as value-channel `Path?` inputs, verify SHA-256 + `ko_list` header + 500 HMM headers/NUL/`hmmstat` once read-only, gate scans on `kofamDb`, and extract into private scratch preserving both backends. | `main.nf:197-199, 319` omits `glob: false` and pre-submission existence checks on `profiles.tar.gz` and `ko_list`, allowing sibling jobs to submit before `VERIFY_KOFAM_DB` fails (`F-04a`). |
| **B6** · CheckM2 | **PASS** | `main.nf:212-219, 320-325`, `modules/verify_checkm2_db.nf:14, 20-31`, `modules/checkm2.nf:12-16, 28, 48` bind single `.dmnd` with `checkIfExists: true, glob: false`, verify SHA-256, keep grouped `faaFiles.combine(checkm2Db)`, preserve `--genes -x faa --database_path` and local precedence/skip semantics. | Offline tests did not execute the cloud `dmnd != null` branches (`G-02`). |
| **B7** · optional pathway file | **PASS (minor glob gap)** | `main.nf:210, 326-328`, `modules/tethys_index.nf:12, 16, 25-56` pass value-backed nullable `Path?`, quote staged name, verify SHA-256 on both explicit and packaged `kegg_pathway_profiler` resource, and fail before `tethys-index.py` if both are absent. | `main.nf:210` calls `file(pathway_db, checkIfExists: true)` without `glob: false` (`F-10`). |
| **B8** · S3 path identity | **PARTIAL** | `main.nf:58-83, 184, 232-236` add `pathLocator()` (`toUriString()`), protect S3 relative samplesheet resolution from CWD shadowing, and serialize `index` via `pathLocator(index)`. | Double-slash trailing-slash bugs remain in `main.nf:175-180, 233, 398, 401-402`; no non-empty guard on `index_revision` at `main.nf:232-236` (`F-04b`, `F-04c`); `S3` `HeadObject`/`HeadBucket` broken by `s3:ListBucket` `s3:prefix` condition (`F-01`). |
| **B9** · Batch config & CheckM2 resources | **PARTIAL** | `conf/awsbatch.config:1-44` defines all 13 process containers, CPUs, memory, and time bounds matching `02_aws_batch_spec.md:81-95` (including `CHECKM2`: 1 vCPU, 16 GiB, 6 h, `terminate`, `maxRetries = 0`). | Omits `aws.batch.logsGroup` (`F-03`); `conf/awsbatch.config:12` misses `-stub-run=true`/`-stub=true` (`F-05`); `checkBatchProcesses` (`main.nf:281-304`) has capacity/policy preflight gaps (`F-06`). |
| **R3** · SAM scratch | **PASS (needs 5B verify)** | `infra/awsbatch/stack.yaml:30-33, 155-162` sets encrypted 200 GiB gp3 root volume (`DeleteOnTermination: true`) with `MinValue: 200`; `modules/profile_func.nf` mapping flags untouched. | Relies on implicit `ECS_AL2023` `cloud-init` partition/XFS auto-grow with no `UserData` fallback; must verify `df -h` / `lsblk` in Stage 5B (`F-08`). |
| **R4** · many KOfam objects | **PASS** | Two staged objects (`profiles.tar.gz` + `ko_list`) per `VERIFY_KOFAM_DB` and `KOFAM_SCAN` (`main.nf:198-204`). | Same preflight gap as B5 (`F-04a`). |
| **R5** · schedulable memory | **PARTIAL** | `infra/awsbatch/stack.yaml:256, 259` limits CE to `[m6i.2xlarge, m6a.2xlarge]` (8 vCPU, 32 GiB nominal) with `MaxvCpus: 8`. | `main.nf:283, 293` fails to enforce the 16,384 MiB idle-worker minimum in `profile`/`merge` modes, lacks documentation for `TETHYS_AWS_REGISTERED_MEMORY_MIB`, and admits up to `32767 MiB` if env var is over-reported (`F-06a`). |
| **R6** · retry and time | **PARTIAL** | `conf/awsbatch.config:5, 20-44` sets `aws.batch.maxSpotAttempts = 2`, global + named `CHECKM2` `errorStrategy = 'terminate'`, `maxRetries = 0`, and wall-clock `time` on all 13 processes. | `checkBatchProcesses` (`main.nf:281-303`) does not validate `time >= 60s`, `errorStrategy`, `maxRetries`, or `maxSpotAttempts` against `-c` overrides (`F-06b`). |
| **R7** · image entrypoint/perms/utils | **PASS (minor gap)** | No speculative entrypoint/UID rewrites; base `${MAMBA_USER}` restored (`docker/Dockerfile.awsbatch:28`). | `aws --version` checked as `root` at line 22 rather than `${MAMBA_USER}` (`F-07`). |
| **R8** · dependency & pathway drift | **PASS** | `envs/*.yml` untouched; `modules/tethys_index.nf:48-55` checks `importlib.resources` + SHA-256 and fails offline before `tethys-index.py` if missing. | Cloud branch unexecuted offline (`G-02`). |
| **R9** · channel exhaustion | **PASS** | Value channels (`channel.value(...)`) used for `profilesArchive`, `koList`, `dmnd`, `pathway_db`, `indexChannel`; `faaFiles`/`ffnFiles`/`genomeFiles` remain sorted list channels. | `build` + `all` multiplicity with real cloud inputs remains gated on Stage 5C/5D. |
| **R10** · resume | **PARTIAL** | `modules/merge_artifacts.nf:7` (`cache (params.mode != 'merge')`) and `main.nf:232-236` mtime/size revision preserved; `stack.yaml:34-37, 69-72` sets `WorkRetentionDays` default 30 (`MinValue: 14`). | Empty `index_revision` is not rejected (`F-04c`); `main.nf:233` trailing slash could produce `//**` breaking revision hashing (`F-04b`). |
| **R11** · local config leakage | **PARTIAL** | `nextflow.config:52-58` local include preserved; `main.nf:315-347` rejects non-S3 paths for active-mode inputs/work/outdir. | Does not detect or reject non-path analytical overrides (`params.skip_checkm2`, `params.kofam_cpus`, `params.annotation_backend` from `conf/local.config.example:6-8`) if `conf/local.config` exists in launch CWD (`F-06c`); offline test passed only via `Session.init()` failure (`G-01`). |

---

## 2. Confirmed Defects and Risks

### F-01 [HIGH] `s3:ListBucket` with strict `StringLike: s3:prefix` breaks `HeadBucket` and missing-object `HeadObject` 404 semantics

- **References:**
  - `infra/awsbatch/stack.yaml:230-235` (`TaskRole` inline policy `TaskStaging`)
  - `infra/awsbatch/stack.yaml:324-329` (`DriverPolicy`)
  - Callers affected: `main.nf:70` (`direct.isFile()`), `main.nf:344` (`file(params.index_dir, glob: false).isDirectory()`), `main.nf:350-351` (`root.isDirectory()`), `main.nf:398-399` (`defaultIndex.exists()`), and Nextflow `nf-amazon` (`S3FileSystemProvider` / `AwsBatchTaskHandler` polling `.exitcode` and probing virtual S3 directories).
- **Defect:** Both `TaskRole` and `DriverPolicy` grant `s3:ListBucket` on `!GetAtt DataBucket.Arn` **only** under:
  ```yaml
  Condition:
    StringLike:
      s3:prefix: [inputs, 'inputs/*', references, 'references/*', work, 'work/*', results, 'results/*']
  ```
  In AWS S3 IAM evaluation:
  1. **`HeadBucket`** authorizes against `s3:ListBucket` with **no `s3:prefix` context key** present. `StringLike` evaluates to `false` when the key is missing, returning HTTP **403 `AccessDenied`**.
  2. **`HeadObject` / `GetObject` on any non-existent key** (e.g., checking whether a virtual S3 directory marker exists before listing, `defaultIndex.exists()` in standalone `--mode merge` without a built index, Stage 5C negative checks for a missing prefix, or `AwsBatchTaskHandler` polling `.exitcode` before completion) authorizes `s3:GetObject` and then checks `s3:ListBucket` to decide between **404 `NoSuchKey`/`NotFound`** and **403 `AccessDenied`**. Because `HeadObject`/`GetObject` requests do **not** populate `s3:prefix`, the conditional `s3:ListBucket` statement evaluates to `false`, causing S3 to mask every missing key as **403 `AccessDenied`**.
- **Impact:** Nextflow `S3Path.exists()` / `isDirectory()` / `isFile()` and `nf-amazon` bucket/task probes can abort with `AccessDenied` (403) instead of cleanly observing `false` (404), blocking `--mode merge` without an index, Stage 5C missing-prefix checks, and potentially job startup/completion polling.
- **Remediation direction:** Because `DataBucket` (`stack.yaml:49-82`) is a dedicated single-purpose private validation bucket, grant `s3:ListBucket` on `!GetAtt DataBucket.Arn` without a blocking `StringLike: s3:prefix` condition (or use `StringLikeIfExists` while confirming in Stage 5B that both `HeadBucket` and missing-key `HeadObject` return 200/404).

---

### F-02 [HIGH] `ShutdownPolicy` scopes `cloudformation:DescribeStacks` to `!Ref 'AWS::StackId'` while `emergency-shutdown.sh` requires a bare `STACK_NAME`

- **References:**
  - `infra/awsbatch/stack.yaml:371-373` (`ShutdownPolicy`: `Action: cloudformation:DescribeStacks`, `Resource: !Ref 'AWS::StackId'`)
  - `infra/awsbatch/emergency-shutdown.sh:32` (`! $stack_name =~ ^[A-Za-z][A-Za-z0-9-]{0,127}$`)
  - `infra/awsbatch/emergency-shutdown.sh:61-63` (`aws_call cloudformation describe-stacks --stack-name "$stack_name"`)
  - `README.md:226` (`"$CHECKOUT/infra/awsbatch/emergency-shutdown.sh" "$ACCOUNT_ID" "$STACK" 1800`)
- **Defect:** `ShutdownPolicy` restricts `cloudformation:DescribeStacks` strictly to the single literal stack UUID ARN (`!Ref 'AWS::StackId'`, i.e. `arn:aws:cloudformation:us-west-2:<acct>:stack/<name>/<uuid>`). Meanwhile, `emergency-shutdown.sh:32` explicitly rejects full StackId ARNs (colon/slash characters fail the regex) and invokes `aws cloudformation describe-stacks --stack-name "$stack_name"` with the short stack name.
- **Impact:** Per AWS CloudFormation IAM documentation, scoping `cloudformation:DescribeStacks` narrowly to a literal UUID ARN rather than `arn:${AWS::Partition}:cloudformation:${AWS::Region}:${AWS::AccountId}:stack/${AWS::StackName}/*` (and without `cloudformation:ListStacks` if any tooling queries without a UUID) risks immediate `AccessDenied` at `emergency-shutdown.sh:61` during an emergency drain — precisely when the script must not fail — and leaves the operator unable to pass the StackId ARN even as a manual workaround because line 32 rejects it.
- **Remediation direction:** Scope `cloudformation:DescribeStacks` in `ShutdownPolicy` to `!Sub 'arn:${AWS::Partition}:cloudformation:${AWS::Region}:${AWS::AccountId}:stack/${AWS::StackName}/*'` (and verify `emergency-shutdown.sh` using the actual shutdown principal in Stage 5B before any scientific run).

---

### F-03 [HIGH] Cross-file mismatch on CloudWatch `BatchLogGroup`: omitted from `conf/awsbatch.config` and `main.nf` preflight, and unreadable by `DriverPolicy`

- **References:**
  - `infra/awsbatch/stack.yaml:125-129, 414-415` (`BatchLogGroup` at `/aws/batch/${AWS::StackName}/job`, `RetentionInDays: 14`, output `BatchLogGroupName`)
  - `conf/awsbatch.config:1-66` (maps `TETHYS_AWS_QUEUE`, `TETHYS_AWS_JOB_ROLE`, and `TETHYS_AWS_*_IMAGE` via `env(...)`, but never sets `aws.batch.logsGroup`)
  - `main.nf:301-303` (checks `settings.process.queue` and `settings.aws.batch.jobRole`, never checks `settings.aws.batch.logsGroup`)
  - `README.md:184-185, 192` (generates an ad-hoc `batch-ops.config` setting `aws.batch.logsGroup` and injects `-c batch-ops.config`)
  - `infra/awsbatch/stack.yaml:283-340` (`DriverPolicy` has zero CloudWatch Logs read permissions)
  - Spec: `02_aws_batch_spec.md:69, 75, 150`
- **Defect:** Unlike every other stack output (`JobQueueArn`, `JobRoleArn`, repository URIs), `BatchLogGroupName` is **not** wired into `conf/awsbatch.config` or validated by `main.nf:301-303`. Instead, Commit 6 introduced an ad-hoc `-c batch-ops.config` workaround in `README.md:184`.
- **Impact:**
  1. Any launch following `02_aws_batch_spec.md:69` (`nextflow run <checkout> -profile awsbatch ...`) without `-c batch-ops.config` silently ignores `BatchLogGroup` and logs to AWS Batch's default `/aws/batch/job` log group, which defaults to **Never Expire** retention (violating the 14-day retention mandate in `02_aws_batch_spec.md:75`).
  2. Even with `batch-ops.config`, `DriverPolicy` grants no `logs:DescribeLogStreams` / `logs:GetLogEvents` on `${BatchLogGroup.Arn}:*`, so the driver identity cannot capture CloudWatch logs required as Stage 5B evidence (`02_aws_batch_spec.md:150`).
- **Remediation direction:** Wire `aws.batch.logsGroup = env('TETHYS_AWS_LOGS_GROUP')` in `conf/awsbatch.config`, validate it in `main.nf:301-303` (removing the ad-hoc `batch-ops.config` indirection in `README.md:184, 192`), and grant `DriverPolicy` read-only `logs:DescribeLogStreams` / `logs:GetLogEvents` scoped to `BatchLogGroup`.

---

### F-04 [HIGH] Preflight and S3 path-handling defects in `main.nf` (B5, B8, R2, R10)

Three concrete defects in `main.nf`:

1. **F-04a — No pre-submission existence check or `glob: false` on `--kofam_db` (`main.nf:197-200, 319`):**
   - `checkBatchInputs` (`main.nf:319`) only regex-validates `requireS3(params.kofam_db, '--kofam_db')`. Unlike `--checkm2_db` (`main.nf:213`, `file(checkm2_db, checkIfExists: true, glob: false)`), `--pathway_db` (`main.nf:210`, `checkIfExists: true`), `--samplesheet` (`main.nf:156`, `checkIfExists: true`), and `--index_dir` (`main.nf:344`, `.isDirectory()`), `main.nf:197-199` resolves `kofamRelease = file(kofam_db)` without `glob: false` and never verifies that `profiles.tar.gz` and `ko_list` exist before workflow execution.
   - **Impact:** A typo in `--kofam_db` or an unpacked/incomplete S3 KOfam prefix passes `checkBatchInputs` and allows `CLUSTER_SKANI`, `PRODIGAL_PYRO` (×G), and `VERIFY_CHECKM2_DB` to submit to AWS Batch and launch Spot EC2 instances before `VERIFY_KOFAM_DB` fails during staging — violating `02_aws_batch_spec.md:71` (*"Before any job submission, validate the effective configuration for the requested mode"*). Glob characters in `--kofam_db` also cause `file(kofam_db)` to return a `List`, throwing `MissingMethodException` on `.resolve(...)`.

2. **F-04b — Unnormalized trailing-slash S3 string interpolation (`//`) in `main.nf:175-180, 233, 398, 401-402`:**
   - While `main.nf:350` carefully uses `file(params.outdir, glob: false).resolve("profile/${branch}")` and `modules/build_manifest.nf:35` strips trailing slashes (`params.outdir.replaceAll('/+$', '')`), `main.nf:398, 401-402` (`--mode merge`) still build paths via string interpolation:
     - `main.nf:398`: `defaultIndex = file("${params.outdir}/build/tethys/index")`
     - `main.nf:401`: `taxProfiles = channel.value([file("${params.outdir}/profile/tax", checkIfExists: true)])`
     - `main.nf:402`: `funcProfiles = channel.value([file("${params.outdir}/profile/func", checkIfExists: true)])`
   - Similarly, `main.nf:175-180` interpolates `"${genomes_dir}/*.fna"` / `"${genomes_dir}/**/*.fna"`, and `main.nf:233` interpolates `"${pathLocator(index)}/**"`.
   - **Impact:** Passing a trailing-slash S3 URI (explicitly required to be tested in Stage 5C, `02_aws_batch_spec.md:152`) such as `--outdir s3://bucket/results/val1/` passes `checkBatchInputs` (`main.nf:350`), then constructs literal double-slash S3 keys (`s3://bucket/results/val1//build/tethys/index`, `...//profile/tax`, `...//profile/func`). Because `/` is a literal character in S3 object keys, `defaultIndex.exists()` silently evaluates `false` (silently dropping index-aware optional-table checks in `--mode merge`) and `profile/tax` / `genomes_dir` / `index_revision` lookups can fail or return empty.

3. **F-04c — Missing non-empty assertion on `index_revision` (`main.nf:232-236`):**
   - `02_aws_batch_spec.md:22, 152` states: *"A blank S3 revision for a populated index fails acceptance"* and *"empty index revision fails"*.
   - `main.nf:232-236` runs `files("${pathLocator(index)}/**", type: 'file', hidden: true).collect { ... }.sort()` without asserting non-emptiness via `requireNonEmptyItems(...)`. If S3 recursive globbing returns `[]` (e.g., due to `//**` from F-04b or an empty index directory), `PROFILE_TAX` and `PROFILE_FUNC` silently execute with `index_revision = []`, silently breaking B8/R10 cache invalidation.

---

### F-05 [HIGH] `-stub-run` refusal guard in `conf/awsbatch.config:12` misses `=`-value CLI flags (`-stub-run=true`, `-stub=true`) and rejects `-stub-run false`

- **References:**
  - `conf/awsbatch.config:9-18` (`if( args && args.any { arg -> arg in ['-stub', '-stub-run'] } )`)
  - `main.nf:307-309` (`if( workflow.stubRun )`)
  - Spec: `02_aws_batch_spec.md:149` (Stage 5A stub safety)
- **Defect:** Nextflow's JCommander CLI parser accepts `-stub-run=true` and `-stub=true` as single argv tokens, as well as `-stub-run false`. `conf/awsbatch.config:12` only checks exact membership `arg in ['-stub', '-stub-run']`.
- **Impact:** Running `nextflow run ... -profile awsbatch -stub-run=true` (or `-stub=true`) bypasses `conf/awsbatch.config:12`, allowing `Session.init()` to open the S3 `workDir` and make AWS S3 API calls before `main.nf:307` catches `workflow.stubRun` (violating zero AWS calls on stub refusal in `02_aws_batch_spec.md:149`). Conversely, `-stub-run false` is falsely rejected at config parse time.
- **Remediation direction:** Match `-stub`, `-stub-run`, `-stub=true`, `-stub-run=true` (respecting an explicit `false` value following `-stub`/`-stub-run`).

---

### F-06 [MEDIUM] `checkBatchProcesses` / `checkBatchInputs` (`main.nf:265-357`) capacity, policy, and R11 validation gaps

- **References:**
  - `main.nf:265-357` (`checkBatchProcesses`, `checkBatchInputs`)
  - `nextflow.config:52-58`, `conf/local.config.example:6-8`
  - `conf/awsbatch.config:1-66`, `README.md:176-201`
  - Spec: `02_aws_batch_spec.md:37, 71, 79, 97, 101`
- **Confirmed defects/risks:**
  1. **Mode-dependent bypass of 16,384 MiB idle-worker floor & undocumented `TETHYS_AWS_REGISTERED_MEMORY_MIB` (`main.nf:283, 293`):**
     - `02_aws_batch_spec.md:97` requires *"at least 8,192 CPU units and 16,384 MiB registered on an idle allowed worker"*.
     - Because `main.nf:283` sets `memoryMiB = (env('TETHYS_AWS_REGISTERED_MEMORY_MIB') ?: '16384').toInteger()` and line 293 only rejects `memory > memoryMiB` for active-mode processes, setting `TETHYS_AWS_REGISTERED_MEMORY_MIB=15600` (a 16 GiB nominal worker) fails `build`/`all` (`TETHYS_INDEX` = 16,384 MiB), **but silently passes `--mode profile` (max 12,288 MiB) and `--mode merge` (6,144 MiB)**.
     - Conversely, `memory >= 32768` (`main.nf:293`) allows setting `TETHYS_AWS_REGISTERED_MEMORY_MIB=32000` (above the real ~30,800–31,300 MiB ECS registered memory on `m6i.2xlarge`/`m6a.2xlarge`), admitting unschedulable `31.5.GB` requests.
     - `TETHYS_AWS_REGISTERED_MEMORY_MIB` is undocumented in both `README.md:176-201` and `conf/awsbatch.config`; if measured CheckM2 RSS exceeds 16 GiB on a 32 GiB `m6i.2xlarge` worker and an operator increases `CHECKM2` memory via `-c`, preflight rejects it against the silent `16384` default. Non-integer values also throw an unhandled `NumberFormatException`.
  2. **Incomplete policy checks and fragile Nextflow internal API usage (`main.nf:282-303`):**
     - `checkBatchProcesses` checks only `cpus`, `memory`, `container`, `queue`, and `jobRole`. It never validates `request.getExecutor() == 'awsbatch'`, `request.getErrorStrategy() == 'terminate'`, `request.getMaxRetries() == 0`, `request.getTime() >= 60s` (`attemptDurationSeconds` minimum), `aws.region == 'us-west-2'`, `aws.batch.maxSpotAttempts`, `aws.batch.logsGroup`, or `executor.queueSize` — so a `-c` override or stale config can silently break bounded failure/timeout policies (R6).
     - `main.nf:282, 287-290` reaches into private Nextflow internals (`nextflow.Global.session.config`, `new nextflow.script.ProcessConfig([label: labels])`, `new nextflow.script.dsl.ProcessConfigBuilder(directives).applyConfig(...)`, `directives.createTaskConfig()`), which ignores module-declared directives (e.g., `modules/checkm2.nf:8-9`), breaks if any `-c` override uses a dynamic closure for `cpus`/`memory`, hardcodes `['PRODIGAL_PYRO', 'MERGE_ARTIFACTS']` (`main.nf:286`), and truncates sub-MiB remainders via `toMega()` (`size >> 20`).
  3. **Partial R11 local-config isolation (`main.nf:306-357` vs `nextflow.config:52-58`):**
     - `main.nf:317-347` catches host-local DB paths injected by `conf/local.config`, but does not warn or fail when `new File('conf/local.config').exists()` in the launch CWD and silently injects non-path overrides from `conf/local.config.example:6-8` (`params.skip_checkm2`, `params.kofam_cpus`, `params.annotation_backend = 'pykofamsearch'`).

---

### F-07 [MEDIUM] macOS ARM64 image build and platform-inspection hazards in `README.md` and `docker/Dockerfile.awsbatch` (B2, R7)

- **References:**
  - `README.md:153-163` (`push_image()` function)
  - `docker/Dockerfile.awsbatch:6-12, 22, 28`
  - Spec: `00_scope_and_acceptance.md:11` (macOS Apple Silicon host), `02_aws_batch_spec.md:47, 73, 148`
- **Confirmed defects/risks:**
  1. **`README.md:162-163` breaks under OCI provenance attestations:** Modern Docker Buildx (≥ 0.10) attaches provenance attestations by default unless `--provenance=false` is passed (and Docker Desktop's containerd image store pushes an OCI Image Index). For an image index, `docker buildx imagetools inspect --format '{{json .Image}}'` emits a **platform-keyed JSON map** (`{"linux/amd64": {"os": "linux", "architecture": "amd64", ...}}`) rather than a top-level `.os`/`.architecture` object, causing `jq -e '.os == "linux" and .architecture == "amd64"'` (`README.md:163`) to fail with exit code 1.
  2. **`README.md:153` fails under `docker-container` buildx builders:** `docker buildx build --platform linux/amd64 --load --build-arg "BASE_IMAGE=$base"` cannot resolve a local-only Docker daemon base image (`tethys-nf-build:latest`) if the active buildx builder uses the `docker-container` driver rather than `--builder default`.
  3. **`README.md:156-157` and `docker/Dockerfile.awsbatch:10, 22`:** `docker run --rm "$uri:$IMAGE_TAG" cat ...` omits `--platform linux/amd64` on ARM64 macOS; `docker/Dockerfile.awsbatch:10` fetches `awscli-exe-linux-x86_64-2.17.65.zip` without SHA-256 or GPG signature verification; and line 22 validates `aws --version` while still `USER root` rather than after `USER ${MAMBA_USER}` (`line 28`).

---

### F-08 [MEDIUM] Cross-file IAM, root-volume, and operator-runbook gaps in `infra/awsbatch/stack.yaml` and `README.md`

- **References:**
  - `infra/awsbatch/stack.yaml:151-175, 241-245, 252, 283-340, 378-380`
  - `README.md:107-129, 174-185, 232-235`
- **Confirmed defects/risks:**
  1. **Over-scoped `TaskRole` writes on `results/*` (`stack.yaml:241-245`):** Grants `s3:PutObject`, `s3:DeleteObject`, `s3:AbortMultipartUpload`, and `s3:ListMultipartUploadParts` on `${DataBucket.Arn}/results/*`. Under standard S3 staging (`publishDir mode: 'copy'`), tasks only write to `work/*` and read from `results/*` (in standalone `profile`/`merge`); publishing to `results/*` is executed by the driver (`DriverPolicy`). Allowing worker containers to write/delete `results/*` unnecessarily exposes published and golden outputs to task-side corruption.
  2. **IAM scoping inconsistencies across `DriverPolicy` and `ShutdownPolicy` (`stack.yaml:289-291, 312-314, 378-380`):**
     - `DriverPolicy:289-291` (`Resource: '*'`) omits the `aws:RequestedRegion: !Ref 'AWS::Region'` condition applied in `ShutdownPolicy:393-395`.
     - Both `DriverPolicy:312-314` and `ShutdownPolicy:378-380` permit `batch:CancelJob` / `batch:TerminateJob` on `arn:aws:batch:us-west-2:<acct>:job/*` (any Batch job in the account/region) rather than scoping via `aws:ResourceTag` on stack-tagged jobs.
     - `README.md:174, 179-184` and `232-235` invoke `$(stack_output ...)` after instructing the operator to switch to the driver identity and shutdown identity respectively, assuming `$stack_outputs` persists from the provisioning shell (`README.md:123-127`). If opened in a fresh driver shell, `DriverPolicy` does not even permit `cloudformation:DescribeStacks` to re-query outputs.
  3. **Root filesystem auto-expansion unguarded in `WorkerLaunchTemplate` (`stack.yaml:151-175`):** `BlockDeviceMappings` sets `/dev/xvda` to 200 GiB gp3 (`lines 157-162`) with no `UserData` `growpart`/`xfs_growfs` fallback. While `ECS_AL2023`'s default `cloud-init` normally resizes the root partition on initial boot, any AMI regression leaves Docker layers and task scratch confined to the 30 GiB default partition — making Stage 5B's `df -h` / `lsblk` check mandatory before Stage 5C.
  4. **First-time `AWSServiceRoleForBatch` prerequisite undocumented (`stack.yaml:252`, `README.md:107-129`):** Omitting `ServiceRole` relies on `AWSServiceRoleForBatch` existing or being auto-created (requiring `iam:CreateServiceLinkedRole` on the provisioning principal, which can transiently fail on pristine accounts unless pre-created via `aws iam create-service-linked-role --aws-service-name batch.amazonaws.com`).
- **Verified PASS items in `stack.yaml` (no defect):**
  - **Zero-idle-cost compute & networking:** `MinvCpus: 0`, `DesiredvCpus: 0`, `MaxvCpus: 8`, `Type: SPOT`, `AllocationStrategy: SPOT_PRICE_CAPACITY_OPTIMIZED`, `InstanceTypes: [m6i.2xlarge, m6a.2xlarge]` (`stack.yaml:253-259`); free S3 Gateway VPC Endpoint (`stack.yaml:131-138`) with reuse parameter `ExistingS3EndpointId` (`lines 25-29, 46, 416-417`); no NAT Gateway, no paid Interface Endpoints, no EFS/FSx, no always-on driver; `WorkerSecurityGroup` (`lines 140-149`) has zero inbound rules and TCP 443 egress (Amazon VPC Route 53 Resolver at `169.254.169.253` bypasses SGs at the hypervisor level, so DNS resolution still works); `MetadataOptions: HttpTokens: required, HttpPutResponseHopLimit: 1` (`lines 172-174`) blocks container access to host IMDS while ECS Task Role credentials (`169.254.170.2`) and Nextflow's `--region us-west-2` S3 CLI calls remain unaffected.
  - **S3/ECR/Batch hygiene:** Block Public Access + AES256 + `BucketOwnerEnforced` + TLS-only bucket policy (`stack.yaml:55-100`), 30-day `work/` expiry + 3-day incomplete multipart abort (`lines 67-76`), `IMMUTABLE` ECR repos (`lines 105, 113, 121`), `batch:RegisterJobDefinition` restricted to `job-definition/nf-*` and digest-pinned stack repos via `batch:Image` (`lines 299-306`), `iam:PassRole` restricted to `TaskRole.Arn` with `iam:PassedToService: ecs-tasks.amazonaws.com` (`lines 315-320`), `TaskRole` trust policy hardened with `aws:SourceAccount` and `aws:SourceArn` (`lines 217-221`).

---

### F-09 [MEDIUM] `infra/awsbatch/emergency-shutdown.sh` edge cases (chunking, transient API abort, minimum-timeout cutoff, CE/queue transitions)

- **References:**
  - `infra/awsbatch/emergency-shutdown.sh:33, 41, 52, 78-83, 106, 136, 149-151, 161, 172, 182, 191-198, 205, 220, 229-232`
  - Spec: `02_aws_batch_spec.md:107-111`
- **Confirmed defects/risks:**
  1. **Unchunked `observed_volumes` filter (`emergency-shutdown.sh:192-198`):** Whereas `describe-jobs` chunks at 100 (`line 126`) and `describe-auto-scaling-instances` chunks at 50 (`line 179`), lines 193–194 join all `observed_volumes` into a single `ec2 describe-volumes --filters "Name=volume-id,Values=$ids"` call (EC2 caps filter values at 200). Unlikely to trigger at `MaxvCpus: 8`, but inconsistent with the other bounded chunk loops.
  2. **Hard abort on single transient read failure (`lines 41, 52, 106, 136, 151, 161, 172, 182, 191, 196, 205`):** With `AWS_MAX_ATTEMPTS=2` and `--cli-read-timeout 10`, any transient AWS API throttle or 10s read timeout on any of the ~14 polling calls immediately invokes `fail` and exits instead of surfacing the error and retrying within the bounded drain window (`02_aws_batch_spec.md:109`: *"Surface errors and retry the scoped drain"*).
  3. **Minimum-timeout (`120s`) premature exit (`lines 33, 229-232`):** Because each poll runs 14+ separate `aws` CLI subprocesses (typically 15–30s on macOS, longer with active jobs), invoking with the documented minimum `120` seconds breaks out at `line 229` (`deadline - SECONDS <= 60`) without running Poll 2 if Poll 1 exceeds 60s.
  4. **Queue/CE transition strictness (`lines 78-83, 149, 220`):** `scoped_queue` checks `.state == "DISABLED"` without checking `.status == "VALID"`, and `line 149` hard-fails if `.computeResources.desiredvCpus` is temporarily omitted on a CE in transition.
- **Verified PASS items in `emergency-shutdown.sh` (tested offline under macOS `/bin/bash 3.2.57` with a mock `aws` CLI):**
  - **Pagination:** AWS CLI v2 auto-paginates `batch list-jobs`, `ecs list-container-instances`, `ec2 describe-instances`, `ec2 describe-volumes`, and `ec2 describe-network-interfaces` into single JSON payloads bounded end-to-end by `perl alarm` (`lines 51-52, 102-105`).
  - **`STARTING`-race handling:** Forward lifecycle order `SUBMITTED PENDING RUNNABLE STARTING RUNNING` (`line 91`), `cancel-job` for the first three and `terminate-job` for `STARTING|RUNNING` (`lines 110-113`), per-job request errors logged without aborting (`lines 116-118`), `unconfirmed` job set persisted until `describe-jobs` confirms `SUCCEEDED`/`FAILED` for the exact stack queue (`lines 109, 122-140`), and exit 0 only after two consecutive zero-capacity polls 60s apart across queue, jobs, CE `desiredvCpus`/`minvCpus`, ECS `ACTIVE`/`DRAINING`, EC2 instances in `WorkerSecurityGroup`, ASG instances, tagged/observed EBS volumes, and worker ENIs/public IPv4s (`lines 143-228`).

---

### F-10 [LOW–MEDIUM] Subtle local / HPC regressions and side effects when `-profile awsbatch` is inactive

- **References:**
  - `main.nf:24, 69, 156, 210`
  - `modules/tethys_index.nf:11, 15, 24`
  - `modules/tethys_preprocess.nf:12-15, 25-43`
  - `modules/{verify_kofam_db,kofam_scan,verify_checkm2_db,checkm2}.nf`
- **Confirmed side effects:**
  1. **Missing `glob: false` in `file(...)` calls (`main.nf:69, 156, 210`):** Changing `samplesheet: Path?` to `String?` (`main.nf:24`) and wrapping `params.samplesheet` (`line 156`), direct samplesheet paths (`line 69`), and `params.pathway_db` (`line 210`) in `file(..., checkIfExists: true)` without `glob: false` introduces a regression for any local/HPC path containing glob metacharacters (`[`, `]`, `?`, `*`, `{`, `}`, e.g. `/scratch/batch[1]/samplesheet.csv`). Nextflow expands the string as a glob and either fails "not found" or returns a `List<Path>`, crashing `.isFile()` (`main.nf:70`) or typed `Path?` binding (`main.nf:210`).
  2. **Unnecessary local/HPC assembly staging in `TETHYS_INDEX` (`modules/tethys_index.nf:11, 15, 24`):** All assemblies are staged under `genomes/*` unconditionally even when `cloud == false`, where `indexGenomes = genomeList` (`line 24`) reads the original host locators and ignores `genomes/*`. Under default symlink staging this is negligible, but on HPC profiles using `stageInMode = 'copy'` it duplicates all assembly bytes unnecessarily.
  3. **Unconditional `TETHYS_PREPROCESS` manifest rewrite (`modules/tethys_preprocess.nf:12-15, 25-43`):** Runs in local/HPC modes too; requires lowercase `.ffn` suffix (`line 32`) and would raise `IndexError` on any blank line in a custom manifest (`line 38-39`).
  4. **Module signature arity changes:** `TETHYS_PREPROCESS`, `TETHYS_INDEX`, `VERIFY_KOFAM_DB`, `KOFAM_SCAN`, `VERIFY_CHECKM2_DB`, and `CHECKM2` added input channels; all callers inside `main.nf` and `tests/test_workflow.py` are updated, but external DSL2 importers would need to pass `channel.value(null)`.
- **Verified PASS items for local/HPC preservation:**
  - `nextflow.config` (`line 30` only) adds `awsbatch { includeConfig 'conf/awsbatch.config' }`; default, `conda`, `docker`, `linux`, `mac`, all 10 baseline resource selectors (`lines 33-44`), `conda` block (`lines 46-50`), and `conf/local.config` auto-include (`lines 52-58`) are unchanged.
  - Local KOfam `.stub` shortcut and auto-download/repair (`modules/verify_kofam_db.nf:54-138`, `modules/kofam_scan.nf:29-38`), local CheckM2 `--checkm2_db` → `CHECKM2DB` → `${projectDir}/databases/checkm2` precedence (`modules/verify_checkm2_db.nf:33`), and local `CHECKM2` retry policy (`modules/checkm2.nf:8-9`) are completely preserved when `-profile awsbatch` is inactive.

---

## 3. Edge-Case Gaps Missed by Offline Tests

| Gap ID | What the Offline Tests Missed | References |
|---|---|---|
| **G-01** | **`checkBatchInputs()` and `checkBatchProcesses()` (`main.nf:259-357`) were never actually executed offline.** `tests/test_aws_portability.py:2695-2726` passes `-w s3://dummy-bucket/work/local-leak` with `clean_offline_env()`. As `conf/awsbatch.config:9` notes, `Session.init()` opens the S3 workDir *before* `main.nf` `workflow {}` runs; the resulting S3 initialization/credentials error satisfies the loose regex `r"(?i)(s3://|kofam_db|local)"` (`line 2725`), masking untested code paths in `main.nf:259-357` (profile-combination guard, `ProcessConfigBuilder` invocation under `nextflow.enable.types = true`, SHA-256 checks, ECR digest regex, oversized CPU/memory rejection, `merge` root checks, non-`.dmnd` rejection). | `tests/test_aws_portability.py:2695-2726`, `main.nf:259-357`, `conf/awsbatch.config:9` |
| **G-02** | **All cloud `script:` branches across 6 modified modules have zero offline execution tests:** `build_manifest.nf:36-52`, `tethys_index.nf:27-56` (including excluded-genome filtering, packaged-vs-explicit pathway DB, and offline missing-pathway failure), `verify_kofam_db.nf:21-52`, `kofam_scan.nf:40-44` (both `kofamscan` and `pykofamsearch`), `verify_checkm2_db.nf:20-31`, and `checkm2.nf:28`. | `modules/*.nf`, `tests/test_workflow.py`, `tests/test_aws_portability.py` |
| **G-03** | **Stub-run flag variants untested:** `tests/test_aws_portability.py:2677` only passes `-stub-run`, missing `-stub`, `-stub-run=true`, `-stub=true`, and `-stub-run false` (which missed `F-05`). | `tests/test_aws_portability.py:2635-2693`, `conf/awsbatch.config:12` |
| **G-04** | **B8 S3 path & trailing-slash edge cases untested:** No offline unit tests cover `resolveSamplesheetFile` (`main.nf:62-83`) with `scheme == 's3'` vs `'file'` (relative-path CWD-shadowing prevention, explicit `s3://` row, forbidden `/local` row in S3 sheet), `pathLocator` (`main.nf:58-60`), trailing-slash `--genomes_dir`/`--index_dir`/`--outdir` (`F-04b`), empty `index_revision` (`F-04c`), or glob metacharacters (`[`, `?`, `*`) in file paths (`F-10`). | `main.nf:58-83, 175-180, 232-236, 398-402` |
| **G-05** | **Commit 2 & Commit 6 infra/packaging files have zero automated tests:** No CloudFormation/YAML or IAM policy checks for `infra/awsbatch/stack.yaml` (missed `F-01`, `F-02`, `F-03`, `F-08`), no mock-AWS unit test for `infra/awsbatch/emergency-shutdown.sh` (`F-09`), and no check for `docker/Dockerfile.awsbatch` or `README.md` build/inspect commands (`F-07`). | `infra/awsbatch/*`, `docker/Dockerfile.awsbatch`, `README.md` |
| **G-06** | **B1 harness omissions:** `tests/test_aws_portability.py:75-84` omits `VERIFY_KOFAM_DB` (present in `conf/awsbatch.config:46`), single quotes (`'`) in `projectDir`, piped RHS invocation (`prodigal_pyro.nf:34`), and `set -eu` without `pipefail` (`tethys_preprocess.nf:22`, `tethys_index.nf:58`). | `tests/test_aws_portability.py:75-84, 2591-2633`, `conf/awsbatch.config:46-64` |
| **G-07** | **Local `build_phase` workflow test gaps:** `tests/test_workflow.py:274-325` uses `pathway_db = null`, mocks `tethys-preprocess.py` with an empty `genomes.tsv.gz`, and does not exercise: (a) explicit `--pathway_db` with spaces, (b) single-genome `build` (`stageAs` `cds/*`, `genomes/*`, `faa/*` with list length 1), or (c) excluded genomes (0 KO hits) flowing from `TETHYS_PREPROCESS` into `TETHYS_INDEX`. | `tests/test_workflow.py:274-325` |
| **G-08** | **Environment-dependent skips:** Parquet and NetCDF comparator tests (`tests/test_aws_portability.py:2373, 2396`) and the real Parquet→NetCDF merge test (`tests/test_workflow.py:178`) skip silently when `pandas`/`pyarrow`/`xarray`/`h5netcdf` are absent from the test interpreter; must be run in the `tethys` environment per `02_aws_batch_spec.md:174`. | `tests/test_aws_portability.py:2373, 2396`, `tests/test_workflow.py:178` |

---

## 4. Read-Only Verification Run & Prioritized Remediation Checklist

### Read-Only Checks Executed During Review
- `git rev-parse 'pre-aws-baseline^{commit}'`, `git log --stat pre-aws-baseline..feat/aws-batch`, and `git log -p 1d548d4..feat/aws-batch -- tests/test_aws_portability.py docs/` — verified commit scope and zero tampering.
- `PYTHONDONTWRITEBYTECODE=1 python3 -m unittest tests.test_hardening -v` — 13/13 passed.
- `PYTHONDONTWRITEBYTECODE=1 python3 -m unittest tests.test_aws_portability.{FixtureValidatorTests,Layer1PolicyAndTraceTests,Layer2ComparatorTests,B1HelperHarnessTests} -v` — 14 passed, 2 skipped (missing `pandas`/`pyarrow`/`xarray`/`h5netcdf` in system Python).
- `/bin/bash -n infra/awsbatch/emergency-shutdown.sh` and mock-AWS dry run under macOS `/bin/bash 3.2.57` covering `RUNNABLE -> STARTING` race, `cancel-job` -> `terminate-job` promotion, and two zero-capacity polls — exited 0 cleanly.
- Bash test of `conf/awsbatch.config:47-64` `beforeScript` with single-quoted/spaced `projectDir`, `set -eu`, piped RHS, `python -`, and stdin heredoc — rewrote tracked helpers and passed through non-helpers cleanly.
- `git status --short` — clean before and after review (no repo code modified, no AWS resources touched).

### Must-Fix Before Paid AWS Deployment (Stage 5B)
1. **Fix `s3:ListBucket` IAM condition** in `infra/awsbatch/stack.yaml:230-235, 324-329` so `HeadBucket` and missing-key `HeadObject` return 200/404 instead of 403 (`F-01`).
2. **Fix `ShutdownPolicy` `cloudformation:DescribeStacks` ARN** in `infra/awsbatch/stack.yaml:371-373` to `stack/${AWS::StackName}/*` (`F-02`).
3. **Wire `aws.batch.logsGroup = env('TETHYS_AWS_LOGS_GROUP')`** in `conf/awsbatch.config` and validate it in `main.nf:301-303`; add scoped `logs:DescribeLogStreams`/`logs:GetLogEvents` to `DriverPolicy` (`F-03`).
4. **Fix `main.nf` S3 path/preflight gaps:** add `glob: false` + pre-submission existence checks for `--kofam_db` (`profiles.tar.gz` and `ko_list`), replace trailing-slash-unsafe `"${...}/..."` interpolations in `main.nf:175-180, 233, 398, 401-402`, add `glob: false` on `main.nf:69, 156, 210`, and reject empty `index_revision` at `main.nf:232-236` (`F-04`, `F-10`).
5. **Harden `-stub-run` CLI matching** in `conf/awsbatch.config:12` for `-stub-run=true`/`-stub=true`/`-stub-run false` (`F-05`).
6. **Tighten `checkBatchProcesses` / `checkBatchInputs`** (`main.nf:265-357`): enforce the 16,384 MiB idle-worker floor across all modes, document/bound `TETHYS_AWS_REGISTERED_MEMORY_MIB`, validate `executor`/`errorStrategy`/`maxRetries`/`time >= 60s`/`maxSpotAttempts`/`logsGroup`, and reject or warn on `conf/local.config` presence (`F-06`).
7. **Fix `README.md:153-163` image build/inspect commands** (`--provenance=false`, default docker builder note, `--platform linux/amd64` on `docker run`) and restrict `TaskRole` to read-only on `results/*` (`F-07`, `F-08`).
8. **Harden `emergency-shutdown.sh`** to retry transient read errors inside the bounded loop and chunk `observed_volumes` (`F-09`), and add offline tests covering `checkBatchInputs`/`checkBatchProcesses` (using local `-w` override or stubbed executor), cloud module branches, and mock-AWS shutdown (`G-01`–`G-07`).
