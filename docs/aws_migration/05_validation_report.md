# AWS Batch validation report

10–11 December 2026, America/Vancouver. The local preflight and frozen golden comparison in [the Batch specification](02_aws_batch_spec.md) used Docker Desktop and incurred no AWS calls or charges. The separate Stage 5B deployment is recorded [below](#stage-5b-deployment-checkpoint).

**Stage 5A and local equivalence passed.** The saved candidate and all nine baseline comparisons passed under the owner-approved §6 hybrid Salmon limits. The [Stage 5B rerun](#stage-5b-sequential-polling-rerun) passed after the initial account plan restrictions. [Stage 5C](#stage-5c-all-mode-validation) exposed a taxonomic discrepancy investigated in [Stage 5E](#stage-5e-resume-and-native-repeatability).

## Revisions and runtime

| Item | Recorded value |
| --- | --- |
| Tagged baseline | `pre-aws-baseline` at `730b5b600edcd7ddb6c65af33b74537ae7798fab`. [Clean detached worktree](/Users/pedrodimitriu/.codex/worktrees/tethys-aws-stage5a/pre-aws-baseline) |
| Initial review candidate | `feat/aws-batch` at `45350547b5cc12b7c30e0fbdf5da13f213407c60`, with the existing working-tree edits to `main.nf`, `conf/awsbatch.config`, and `tests/test_aws_portability.py`. [Recorded patch](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/candidate-working-tree.patch) |
| Initial review patch SHA-256 | `8e043f7c2fa2c7b2c15fd50e290823d71caaaba8d2d4c464ae8ca6ba2d4f6dc2` |
| Local candidate | `feat/aws-batch` workflow recorded in `c25dcba`, with `main.nf` SHA-256 `bf929bc89111ff210e810af8cbe42d9476a07de061108154dccadc33236b787b`. Initial comparator revision `8fc376c`. |
| Validation driver | Nextflow `26.04.4` build `12445`, Java `21.0.8`, bundled `nf-amazon@3.9.2`. [Versions and driver checksum](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/driver-version.txt) |
| Docker | Docker Desktop `29.7.2`, arm64 VM with `linux/amd64` emulation, 10 CPUs, initially 7.748 GiB RAM. A temporary 17 GiB VM allocation exposed 16.55 GiB to Docker for the 16 GiB index request. [Initial Docker info](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/docker-info.txt) · [Golden capacity](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/docker-info-golden-capacity.txt) |
| Host disk | At intake, 38 GiB free on the APFS data volume backing both Docker and `/private/tmp`. Docker's initial guest filesystem reported 420 GiB free. [Docker storage](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/docker-system-df.txt) · [Guest filesystem](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/docker-filesystem.txt) |

The fixture, references, outputs and logs are under [the persistent Stage 5A directory](/Users/pedrodimitriu/tethys-aws-scratch/stage5a). Both golden runs passed verification against their original 110-file SHA-256 inventories after the move. The archived work directories use relative symlinks for their staged inputs. The original absolute locators remain in the historical manifests. [Golden retry inventory](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/golden-retry.inventory.log) · [Golden repeat inventory](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/golden-repeat.inventory.log)

## Stage 5A local preflight

**PASS** for the two active Batch v1 images, `build` and `tethys`. The owner deferred CheckM2 to a separate post-migration CheckM 1.4+ PR after the frozen CheckM2 baseline image failed to build twice. Its `checkm2==1.0.1` requirement selects `scikit-learn==0.23.2`. Pip tries to build `numpy==1.17.3` in an isolated Python 3.9 build environment for scikit-learn and aborts at `NameError: name 'CCompiler' is not defined`. The tagged Dockerfile, Python pin, and scientific dependency specifications were preserved. All four Batch modes require `--skip_checkm2 true`. The template provisions only the two active ECR repositories. [First CheckM2 build](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/images/baseline-checkm2.build.log) · [Reproduction](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/images/baseline-checkm2.retry.log)

### Image IDs and amd64 manifests

All digests below are SHA-256 values from the local OCI image store. The index digest is Docker's image ID for these multi-manifest images. The amd64 digest identifies the runnable platform manifest. The public `mambaorg/micromamba:1.5.10` amd64 parent was `008e06cd8432eb558faa4738a092f30b38dd8db3137a5dd3fca57374a790825b`. [Public parent manifest](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/micromamba-source-manifest.json)

| Image | OCI index and local image ID | `linux/amd64` manifest |
| --- | --- | --- |
| Baseline build | `edc69946b17c461f9417be99075f806c9de66eb52469847eae82caf9c77ed24c` | `02ff8f021a97b93e4973639f4c9d63d4cd73f5743e20ecc3b0a044da94792ccd` |
| Baseline Tethys | `a95bef4bd3bfc1307c1394226892c0faf3da97b0db9dc5cdb6a54875cb4941e5` | `7cbd1eacdfc8695b67423caa3700823ba75ebeb29c9783acce9c448232f77792` |
| Batch build | `b2ed72b19ad39c47684d2f4eceb4b08c2189544892aadd5e3ccb60e468491fdf` | `0acc16213acf854093853a4f886e01d7d8585f7537cf05067597881330f993e0` |
| Batch Tethys | `f5b696cf14f6ac8896d186fc325053364c29e5ae06e8b215750dffe44568034c` | `a3e85098a2e162da67d696f752edcf5f814b5392d46926b5e80ffa78b0922720` |

Both derivatives retain the exact baseline filesystem layers, configured `mambauser`, and micromamba entrypoint. Their full scientific Conda and pip inventories match their respective baselines, including versions and Conda builds. Counts are 76 Conda and 24 pip entries for build, and 131 Conda and 27 pip entries for Tethys. The inventory sets overlap. [Package inventories and image manifests](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/images) · [Pair verification](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/images/verified-image-pairs.json)

### Image, helper, and configuration checks

| Check | Result |
| --- | --- |
| Entry point, identity, scratch, and wrapper tools | Both derivatives ran as `mambauser` without a mounted checkout and with container networking disabled. Bash, AWS CLI version reporting, `ps`, gzip/gunzip, tar, find, cut, tail, head, grep, wc, and tr were available. The probes wrote scratch files and performed a gzip and tar round trip. [Build](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/images/derivative-build.runtime.log) · [Tethys](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/images/derivative-tethys.runtime.log) |
| Scientific tools and imports | Skani, Pyrodigal, HMMER, KOfamScan, PyKOfamSearch, Salmon, Sylph, Samtools, and the Python analysis imports passed the executable or import probes. |
| B1 | The production `beforeScript` rendered for a path containing spaces. Its child Bash executed the eight tracked helpers from the actual images without a checkout mount. The build image also executed the downloader's `--help` separately. Python stdin, `-c`, `-m`, inline `PYTHONPATH`, and unrelated script dispatch passed. [Build helpers](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/images/derivative-build.b1.log) · [Tethys helpers](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/images/derivative-tethys.b1.log) |
| Pathway resource | `kegg_pathway_profiler/data/database.pkl.gz` is absent in both Tethys images. Both images loaded the same external publisher snapshot, which contains 482 modules. The external pickle and its origin are recorded below. |
| Configs and stack | Nine local profile combinations render identically after normalization of the checkout-local Conda cache directory. The Batch profile defines all 11 active process selectors and their expected resources. The template defines one Spot queue and compute environment with 0/0/8 min/desired/max vCPUs, the specified instance families, ECS AL2023, encrypted 200 GiB gp3 root storage with delete-on-termination, worker and task roles, and the public-subnet/S3 gateway design. This was checked by parsing the template locally. [Config checks](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/preflight.log) · [Batch directives](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/config/awsbatch-process-directives.json) |
| Offline submission guards | All four modes refused both `-stub-run` and enabled CheckM2 with the expected error, before launching a task wrapper. The loopback submit spy received zero requests. [Offline tests](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/offline-suite.log) |
| Local compatibility | The original tagged suite passed all 19 tests. The offline suite passed 49 tests and skipped four environment-gated tests. It exercised the local CheckM2 module, both Batch guards, real Parquet-to-NetCDF merging and resume behavior. [Tagged suite](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/baseline-unittest.log) · [Closeout suite](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/offline-suite.log) |

## §4 frozen fixture and references

The owner approved use of ENA's full-quality split FASTQs for the three frozen accessions because NCBI's catalogue listed the full-quality `.sra` archives only on S3. The two RefSeq assemblies retain the requested top-level and nested layout. The original local KOfam directory was a stub. The search of accessible repositories, project and download directories, mounted volumes, declared DB locations, and package caches identified no compatible complete local KOfam profiles, CheckM2 `.dmnd`, or frozen FASTQ set. [Approved commands and byte counts](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/download-after-approval.sh) · [ENA metadata](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/download-metadata/ena.tsv)

All six source FASTQs matched the ENA compressed sizes and MD5s. Every source read matched its mate in original order. Source pair counts were 5,765,392 for `mock A`, 6,263,773 for `mock-B`, and 5,946,683 for `mock.C`. Seqtk v1.4 with seed 100 produced 500,000 pairs per sample, and `gzip -n` omitted filename and timestamp metadata. The existing `test_materialized_real_fixture_matches_frozen_spec` passed against the captured manifest, whose SHA-256 is `29289d934e3f107dacbd452d5ac1ec365b0fd2d5d01fc4b0a1cffa0f57933613`. [Fixture gate](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/gate-fixture.log) · [Fixture manifest and source accession metadata](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/fixture-manifest.json) · [Source byte hashes](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/fixture-source-hashes.json) · [Preparation tool versions](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/fixture-tools.txt)

| Frozen FASTQ mate | Bytes | Compressed SHA-256 | Uncompressed SHA-256 |
| --- | ---: | --- | --- |
| `SRR17380241_R1` | 43,233,182 | `c39d4ec1de01c7e7f45faa52e217472aeb415df0c76bfcf2940b2a2a636e55a7` | `f2888be67ec58ff69230ab0b1e4fff62f710d672ad0bc9001f90ea8bec537de9` |
| `SRR17380241_R2` | 42,588,115 | `129298fbf0e744e62c028166aacca9fd137c29f3323ce5fac4a549bfb5165a4a` | `86e291655afedaccdd4221c878d305cfc354adfed49eb017fb83ddc085f76433` |
| `SRR17380242_R1` | 42,701,102 | `c2dc8b38b1a8f2da2a679b68057ba3c2024c0c9c4a5a83bf1f490d3057e8925f` | `ff769f58115afeb8b5797b8038b6603b4adcd63ba089492019f8f236ca9f3bc6` |
| `SRR17380242_R2` | 42,439,868 | `c4d0d115b56847e76ec3056927f617f48a76497d8181ff7bfa741186f8d6b441` | `38e43a91c8ebcb532b2bb2d5819feb766176d463af23105bc4e20528899b758a` |
| `SRR17380243_R1` | 43,046,580 | `74894dec67eddf363ee9a209595792589d8cbe416da3f5a8aa33bdaf3588a3d7` | `a13dbfa69b819a8fd1dacdb32c26a14a626d152159261bba45cd0703a299f94c` |
| `SRR17380243_R2` | 42,519,966 | `52c0d9daee3f3380f9144610c9e8af808e0559d7323646846469bd38e699156f` | `2f2855ba8bb876ba8eab77a42a8de40ef42aae020e6dbf9deab0cced676b20f3` |

| Input | SHA-256 |
| --- | --- |
| `genomes/GCF_020181455.1.fna` | `5391b4b3e0bf5225be4634c5a70d91a8588ffc6a883552c1dcbb98c918cd813b` |
| `genomes/nested/GCF_020353915.1.fna` | `3acca1649f884cb50333333f625284f774227356d1c44f677991beed554a1449` |
| `samplesheet.csv` | `059e307195f4afdd5158bc314d09a87889866c412ede6cdc6f7f1098321ba2e2` |
| KOfam `profiles.tar.gz` | `c4b2d53cdd76781007da34a4ddf1643a4e410c48767c961c65de95ebe4220cd8` |
| KOfam plaintext `ko_list` | `9053a47ee265bcf683690e03eee53ee903053b07f247f90c86a2d8b00957d8e1` |
| KOfam unpacked member manifest, 28,038 files including 28,036 HMMs | `2672aca102e67fdfccc04ee049d648d401a475e443624f5dd96815759852df6f` |
| CheckM2 release v2 `checkm2_database.tar.gz` | `8b641b680015cfc24803fbcc0533b6ffca91719c7914a0f5ce06ec6662f97981` |
| CheckM2 release v2 `uniref100.KO.1.dmnd`, 3,082,500,605 bytes | `aff3badcd2bd389539e833b5a0d446c13fb257d71abcb6c73fac38e8ab070acb` |
| External pathway pickle, `KEGG_v2024.8.22` from the exact `2024.10.16` dependency source commit | `bf660d2fcfd4715aa2c9494c4369d7b716d45936b62ef0516ead22081dc07259` |

The reference lock records the upstream object identifiers and checksums alongside the complete unpacked member list. The CheckM2 v2 archive matches the publisher's MD5, `f35c40f58efaf112d29fc187a88af6f5`. [Frozen lock](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/reference-lock.json) · [KOfam member manifest](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/kofam-members.sha256) · [External pathway source](https://github.com/jolespin/kegg_pathway_profiler/blob/da74ad35062d144b02a9a08e94c24171167ea5c2/data/database.pkl.gz) · [CheckM2 database v2](https://zenodo.org/records/5571251) · [GenomeNet KOfam](https://www.genome.jp/ftp/db/kofam/)

A standalone Sylph check with the tagged Tethys image detected both assemblies in each of the three frozen samples at the workflow's default thresholds. This confirms the fixture has a positive signal for the taxonomy gate. [Sylph command and results](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/runs/sylph-fixture-signal)

## §6 Layer 2 local equivalence

The first `--mode all --skip_checkm2 true` golden attempt exited in Nextflow's trace wrapper because `ps` was absent from the tagged build image. The retry mounts the verified derivative's `ps` and `libproc2.so.0` read-only for trace collection. It retains the tagged scientific images and uses a fresh output and work prefix. [First console log](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/runs/golden/console.log) · [First trace](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/runs/golden/trace.tsv) · [Trace utility hashes](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/trace-procps.sha256)

Both fresh tagged `docker,mac` runs exited zero. Each completed 17 tasks and published the same 110 relative file paths, including all six NetCDF artifacts with the exact three sample coordinates. Both assemblies reached indexing. Each run produced 2,848 annotation rows, two Sylph genome detections in each sample, and 15 functional Parquet files per sample. Input checks against the actual task directories confirmed the two distinct KOfam FAA inputs, each sample's correct two mate hashes, and the same staged index with a nonempty file revision list across all six profiling tasks. [Scientific checks and task inputs](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/golden-retry-vs-golden-repeat.json)

| Fresh tagged run | Nextflow session | Trace SHA-256 | Published SHA-256 inventory digest |
| --- | --- | --- | --- |
| `small_stonebraker` | `44966d7a-9999-47f3-94b1-4d1a226c1ed6` | `b35ed777b3e24d37f343648da836e50ced9716af78e20df79e598e2b89f41c21` | `dfaf45758a77c7c4fcf496bcdb857ecd445548924db87273df62dfdb60be79f5` |
| `suspicious_torvalds` | `3df5210f-5cf2-4086-b134-d726ffbf76f5` | `78ee65b7360b3e46f9c68ad02b306c2265d07c77db080f8fb1ea93ad41ed950d` | `320640a1c89cee2d4ed03a0bffb4d0ced36898a373559e55ea66dcf2154914c5` |

The run directories retain each command, effective config, session log, trace, per-file SHA-256 inventory, and outputs. [First completed tagged run](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/runs/golden-retry) · [Second completed tagged run](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/runs/golden-repeat)

### Golden self-consistency

**PASS.** All 80 comparator entries passed for `golden-retry` versus `golden-repeat`, with identical published inventories and zero mismatches. The fixture and both 17-task traces passed independently. All 27 index and three preprocess MD5 entries per run matched their generating files. Both KOfam scans counted as separate logical tasks and their staged FAA files matched the two published genome-specific inputs. [Comparison, normalized fields and task inputs](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/golden-retry-vs-golden-repeat.json) · [Gated tests](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/golden-gated-suite.log)

The nested assembly contained 12 FASTA records per file whose Pyrodigal contig numbers swapped between runs. The comparison verified the approved one-to-one permutation, exact record keys, gene ordinals, all other header fields, sequences and multiplicity. Each manifest's CDS locator matched its own published producer by raw SHA-256. GFF feature rows compared exactly. [Original header differences](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/baseline-gene-calling-differences.txt)

Only Salmon fractional reads and TPM required wider bounds. Across all three samples and both formats, the maximum read difference was 0.023 per cell and 0.005019 in the sum for a sample and table. TPM differed by up to 2.531%, with minimum Spearman correlation 0.999995165. Coverage, prevalence and Sylph outputs had zero observed numerical difference. The §6 bounds were set from the two tagged runs before candidate comparison. [Per-sample measurements](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/tethys-salmon-golden-repeat.csv) · [Acceptance rules](02_aws_batch_spec.md#6-layer-2-acceptance--functional-equivalence)

The separate tagged PyKOfamSearch 2025.9.5 probe reproduced `KeyError: 'enzyme_commission'` against the frozen `ko_list` immediately after HMM loading. The main workflow runs use the specified KOfamScan backend. [PyKOfamSearch evidence](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/runs/pykofam-local-check/console.log)

### Initial local candidate comparison under the two-run limits

The candidate ran `-profile docker,mac --mode all --skip_checkm2 true` against the frozen inputs and tagged amd64 image digests. Session `5f24e2b8-770a-45ee-abab-8212453a747d` resumed after a driver interruption. Nextflow reused five completed tasks and completed the other twelve, including both full KOfam scans, with exit zero. The candidate published all 110 expected files, including all six NetCDFs. Its trace, sample mate hashes, staged index and genome-specific scan inputs passed. [Resumed command](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/runs/candidate/resume.command.sh) · [Trace](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/runs/candidate/resume.trace.tsv) · [Published inventory](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/runs/candidate/published.sha256)

**Failed the original comparator.** One gene in `mock A`, `NZ_CP084014.1_2286` in `GCF_020181455.1`, exceeded the TPM bound. Its value propagates to KOfam feature `K07460` and accounts for all five mismatching entries (three Parquets and two NetCDFs). The difference was present in Salmon's `quant.sf` before table generation or merging.

| Run | Target length (bp) | Effective length | Estimated reads | TPM |
|---|---:|---:|---:|---:|
| `golden-retry` | 354 | 121.470 | 0.023 | 7.062071 |
| `golden-repeat` | 354 | 121.582 | 0.024 | 7.227438 |
| Candidate | 354 | 121.593 | 0.023 | 6.789625 |

The candidate differed from the primary golden by 0.272446 TPM (3.86%). The limit at this cell was 0.183624 TPM. All sample read-mass and rank checks, Sylph fields, keys, discrete counts and binary matrices passed. The baseline-derived tolerance stayed fixed for this comparison. [Candidate comparison and staged-input evidence](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/golden-retry-vs-candidate.json) · [Per-sample numeric measurements](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/tethys-salmon-candidate.csv)

With `.venv` active and all local gate inputs set, the full suite ran 53 tests. Fifty-one passed, the directory-equivalence test failed, and the paid AWS test was skipped. The standalone gated class returned the same failure and passed the frozen-fixture and trace tests. [Full offline suite with candidate](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/full-offline-with-candidate.log) · [Gated tests](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/candidate-gated-suite.log)

### Tagged profile-only repeatability under the two-run limits

Eight fresh `pre-aws-baseline` profile-only runs reused the primary golden index and the same pinned Tethys image, reads and thread count. Each completed seven tasks and published all 66 expected profile and artifact files. The primary golden's full 110-file inventory still matched its recorded checksums after the repeats. [Commands, traces and outputs](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/runs/tagged-profile-repeats)

All eight tagged repeats exceeded at least one frozen Salmon bound. Six of eight exceeded the TPM bound for the same `mock A` gene that failed in the candidate. Its TPM ranged from 7.110378 to 7.843606 across the repeats, up to 11.07% above the primary golden's 7.062071. The candidate's 6.789625 was 3.86% below the primary golden and below the range observed in these repeats. Seven tagged repeats exceeded a TPM limit, four exceeded a fractional-read cell limit, and one exceeded the read-mass limit with a maximum delta of 0.007 reads. Rank, Sylph, schema, keys, discrete counts and binary matrices passed throughout. [Per-run measurements](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/tagged-repeats.csv) · [Full comparator findings](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/tagged-repeats.json)

The tagged repeats establish that the frozen Salmon bounds can reject runs made with the original code and index. The two-run comparator therefore failed Layer 2. Stage 5B stayed on hold, with zero AWS calls during the repeatability check.

### Final comparison under the owner-approved hybrid limits

The calibration used ten archived tagged runs and held the candidate out. Sub-one-read genes spanned up to 0.012 estimated reads. After accounting for the 3.7% TPM relative term, the largest remaining TPM difference against the primary golden was 0.520239. The [§6 acceptance limits](02_aws_batch_spec.md#6-layer-2-acceptance--functional-equivalence) use `0.012 + 0.002 * abs(golden)` for estimated reads and `0.53 + 0.037 * abs(golden)` for TPM. The independent read-mass limit is 0.008 reads per sample and table or NetCDF variable, and the minimum Spearman correlation is 0.9999. Sylph used its standard continuous bound. Discrete counts, keys and binary prevalence matched exactly. [Baseline measurements](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/hybrid/calibration.csv) · [Sub-one-read gene spread](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/hybrid/low-gene-spread.csv)

| Saved comparison against `golden-retry` | Verification | Result |
| --- | --- | --- |
| `golden-repeat` | Full inventory and output comparison, frozen fixture and 17-task trace | **PASS** |
| Eight tagged profile-only repeats | Exact 66-file profile and artifact inventories, frozen fixture and seven-task traces. The staged mates and primary golden index were verified for all 48 profiling tasks. | **PASS** for all eight |
| Local `candidate` | Full inventory and output comparison, frozen fixture and 17-task trace | **PASS** |

The candidate's maximum per-sample read-mass difference was 0.004 reads and its lowest Spearman correlation was 0.999996546. The formerly failing `mock A` gene differed by 0.272446 TPM, within the new 0.791297 TPM bound. All 110 recorded published checksums matched independently for each full run. [Archive verification](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/hybrid/archive-integrity.log) · [Candidate comparison](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/hybrid/gate-candidate.log) · [All gated logs](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/hybrid)

With `.venv` active, the full offline suite with the candidate gates enabled passed 52 tests. Across the ten standalone `GatedAcceptanceTests` runs, all 30 local tests passed. The live AWS test was the sole skip in each invocation. This verification made zero AWS calls and ran zero Docker pipelines. [Full offline suite](/Users/pedrodimitriu/tethys-aws-scratch/stage5a/evidence/closeout/hybrid/full-suite.log)

## Stage 5B deployment checkpoint

**11 December 2026 · PAUSED before submission.** AWS reported `CASE_OPENED` after both pushes for the owner-approved increase in the us-west-2 Standard Spot quota from 5 to 16 vCPUs. The applied limit remained 5. Neither allowed shape fits until at least 8 vCPUs are available. The Batch maximum remains 8. No job entered RUNNABLE. No Nextflow workflow ran and no fixture or reference data was uploaded.

| Check | Evidence |
| --- | --- |
| CloudFormation | `CREATE_COMPLETE`. One valid queue linked to one managed Spot CE with `SPOT_PRICE_CAPACITY_OPTIMIZED`, minimum/initial/maximum 0/0/8, only `m6i.2xlarge` and `m6a.2xlarge`, and ECS AL2023. |
| Network and storage | Four public default subnets, VPC DNS enabled, internet gateway route, no inbound security group rules, HTTPS egress, available S3 gateway endpoint, encrypted private bucket with public access blocked and 14-day log retention on the Batch log group. The launch template specifies encrypted 200 GiB gp3 on `/dev/xvda` with deletion on termination. Worker storage remains untested. |
| Images | Tagged the two Stage 5A local image IDs above and pushed only their amd64 manifests to separate immutable private repositories without rebuilding. Each remote manifest hashed to the corresponding Stage 5A platform digest. Both hashed configuration blobs reported `linux/amd64` and matched the local filesystem layer lists. All 12 stack outputs, launch variables and digest pins are in `~/tethys-aws-scratch/stage5b/aws.env` with mode 0600. |
| Retry simulation | The local `test_bounded_spot_retry_policy_retries_only_host_ec2_up_to_bound` passed. Live job definitions, overrides and attempt counts remain untested. |
| Jobs and capacity | No Batch job IDs, no EC2 instance type observed, no ECS registration or remaining capacity measurements, 0 instance-minutes. [Cost ledger](06_cost_ledger.md) |
| Cleanup | No canary objects found. The scoped shutdown script disabled the empty queue and returned success. The final queue state was `DISABLED / VALID`. The CE stayed enabled and valid with minimum and desired vCPUs at zero. |

The shutdown log in `~/tethys-aws-scratch/stage5b/pause.log` records a 60-second wait between checks. Each poll enumerated SUBMITTED, PENDING, RUNNABLE, STARTING and RUNNING. No completed or failed jobs were present in the queue history either.

| Poll start (UTC) | Active jobs | Desired vCPUs | ECS ACTIVE / DRAINING | EC2 pending / running | Worker volumes | Worker interfaces / public IPv4s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 23:45:55 | 0 | 0 | 0 / 0 | 0 / 0 | 0 | 0 / 0 |
| 23:47:01 | 0 | 0 | 0 / 0 | 0 / 0 | 0 | 0 / 0 |

## Stage 5B transport attempt

**11 December 2026, Vancouver · PAUSED.** On resumption, both Service Quotas reads converged on 32 applied Standard Spot vCPUs in us-west-2. The existing compute environment retained its maximum of 8. The existing stack and private amd64 pins were reused. Neither image was rebuilt or pushed again.

Both probes were submitted on 11 December at 23:55:04 UTC. Batch requested 8 vCPUs. The jobs remained RUNNABLE with no Batch status reason. Auto Scaling first reported `InvalidParameterCombination` at 23:58:02 UTC and repeated the same rejection. The AWS account plan API reported `FREE`, and EC2 reported `FreeTierEligible=false` for both authorized shapes. See [EC2 Free Tier eligibility](https://docs.aws.amazon.com/AWSEC2/latest/UserGuide/ec2-free-tier-usage.html). The owner requested an early drain while reviewing the plan. No account settings or instance choices were changed.

| Image | Batch job ID | Last active state | Shutdown action | Terminal status | Attempts |
| --- | --- | --- | --- | --- | ---: |
| build | `3b8e2247-2ffc-400f-8b3d-5ade3d2692df` | RUNNABLE | `cancel-job` | FAILED, operator cancellation | 0 |
| tethys | `ce739581-ba6e-42a8-b983-dd828104ae8c` | RUNNABLE | `cancel-job` | FAILED, operator cancellation | 0 |

The registered definitions and submitted jobs matched the expected image digests, task role, CloudWatch log group, 1 vCPU, 1,024 MiB, no host mounts and a 300-second timeout. The command and target prefix matched the submitted overrides. Both retry strategies allowed two total attempts with RETRY only for `Host EC2*` and EXIT for other reasons. The local bounded retry simulation passed. No Nextflow run, dataset upload or Stage 5C work occurred.

The shutdown script began polling at 00:00:59 UTC on 12 December. It disabled the queue and cancelled both jobs. Their terminal reasons matched the shutdown request. The first poll still showed 8 desired vCPUs and did not count toward the two zero checks. The two temporary job definitions were deregistered, the expiring canary permission was removed and `scratch-canary/` was empty. Private evidence is in `~/tethys-aws-scratch/stage5b/probes/`.

**Drain verified.** The script waited 60 seconds between checks and exited successfully. Both polls below found the queue disabled with SUBMITTED, PENDING, RUNNABLE, STARTING and RUNNING empty. A separate read confirmed a valid disabled queue, exactly the two cancelled jobs in its history and zero desired and actual Auto Scaling capacity. The [ledger](06_cost_ledger.md) records zero instance-minutes.

| Poll start (12 December UTC) | Active jobs | Desired vCPUs | ECS ACTIVE / DRAINING | EC2 pending / running | Worker volumes | Worker interfaces / public IPv4s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 00:03:11 | 0 | 0 | 0 / 0 | 0 / 0 | 0 | 0 / 0 |
| 00:04:16 | 0 | 0 | 0 / 0 | 0 / 0 | 0 | 0 / 0 |

**Open checks.** Neither job started, so there were no live ECS capacity, filesystem, root volume, CloudWatch delivery or S3 checksum measurements. The deliberate failure, timeout, running-job termination and scale-in from a live worker remain untested. The queue remains disabled pending owner review.

## Stage 5B Paid-plan attempt

**12 December 2026, Vancouver · STOPPED under the fail-fast rule.** AWS reported `PAID / ACTIVE` and an applied quota of 32 Standard Spot vCPUs in `us-west-2`. The existing CloudFormation stack was `CREATE_COMPLETE`. Its dedicated queue was enabled at 23:36:11 UTC and still mapped exclusively to the existing managed Spot compute environment. The environment had `minvCpus=0`, `maxvCpus=8`, and only `m6i.2xlarge` and `m6a.2xlarge`.

| Image | Batch job ID | Last active state | Shutdown action | Terminal status | Attempts |
| --- | --- | --- | --- | --- | --- |
| build | `7d5b8b3f-f514-4592-b1f3-cbbd78bce308` | RUNNABLE | `cancel-job` | FAILED, operator cancellation | 0 |
| tethys | `c1c6b427-5ed6-4872-be0a-84e6bcfec8a9` | RUNNABLE | `cancel-job` | FAILED, operator cancellation | 0 |

The registered definitions and Batch descriptions matched the pinned digests, task role, CloudWatch destination, 1 vCPU, 1,024 MiB, no host mounts, and a 300-second timeout. The command and S3 target matched the submission overrides. The definitions and submissions allowed two total attempts, with RETRY only for a `Host EC2*` status and EXIT for other reasons. The local bounded retry test passed.

At 23:36:26 UTC, the AWS CLI returned the following credential-acquisition error during `batch describe-jobs` in a concurrent monitoring poll. The operator stopped submissions and invoked `infra/awsbatch/emergency-shutdown.sh`.

```text
aws: [ERROR]: An error occurred (429) when calling the CreateOAuth2Token operation (reached max retries: 0): Rate exceeded.
```

The script disabled the queue, cancelled both jobs and finished at 23:38:44 UTC, 2 minutes 18 seconds after shutdown began. Both jobs reached terminal FAILED with the operator cancellation reason. The script waited 60 seconds between polls. Each of the two qualifying polls found the queue disabled and SUBMITTED, PENDING, RUNNABLE, STARTING and RUNNING empty.

| Poll start (UTC) | Active jobs | Desired vCPUs | ECS ACTIVE / DRAINING | EC2 pending / running | Worker volumes | Worker interfaces / public IPv4s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 23:37:34 | 0 | 0 | 0 / 0 | 0 / 0 | 0 | 0 / 0 |
| 23:38:39 | 0 | 0 | 0 / 0 | 0 / 0 | 0 | 0 / 0 |

The queue remained disabled. Cleanup verified `scratch-canary/` was empty, removed the expiring canary IAM grant and deregistered both probe definitions. Private evidence is in `~/tethys-aws-scratch/stage5b/paid-plan-2026-12-12/`.

No instance type was observed and no ECS CPU or memory registered. Both jobs stopped before container startup, so the live root volume, guest memory, filesystem free space, mounts, writable scratch, CloudWatch delivery and S3 round trips were unverified. The deliberate failure, timeout and live termination probes remain open. Stage 5C remains gated. [Cost ledger](06_cost_ledger.md#12-december-2026--paid-plan-attempt)

## Stage 5B sequential polling rerun

**12 December 2026, Vancouver.** The rerun used the existing stack and the same two pinned ECR digests. AWS reported `PAID / ACTIVE` and 32 applied Standard Spot vCPUs in `us-west-2`. The operator warmed the AWS session with STS at 23:44:55 UTC before queue enablement. Each monitoring round used one AWS CLI command at a time, with a 17-second minimum between rounds. Read-only calls could retry `429 CreateOAuth2Token` twice, with a 15-second wait per retry.

The queue was `ENABLED / VALID` at 23:45:13 UTC, with one managed Spot compute environment and `minvCpus=0`, `maxvCpus=8`. Its two configured types were `m6i.2xlarge` and `m6a.2xlarge`. Spot selected an `m6a.2xlarge`. The worker registered 8,192 CPU units and 31,358 MiB. With a single 1-vCPU, 1,024-MiB job assigned, ECS reported 7,168 CPU units and 30,334 MiB remaining. The worker's `/dev/xvda` was a 200 GiB encrypted gp3 root volume with delete-on-termination.

### Transport and storage

| Pinned image | Batch job ID | Status and attempts | `uname -m` | `free -h` total / available | `df -h "$PWD" /tmp` total / free | CloudWatch events |
| --- | --- | --- | --- | --- | --- | ---: |
| build | `b00d2052-2302-4744-827e-91b189992ff0` | SUCCEEDED, 1 attempt, exit 0 | `x86_64` | 30 GiB / 29 GiB | 200 GiB / 195 GiB on both paths | 44 |
| tethys | `7e166f5f-20d1-4b8d-89db-90bd67932364` | SUCCEEDED, 1 attempt, exit 0 | `x86_64` | 30 GiB / 29 GiB | 200 GiB / 194 GiB on both paths | 44 |

ECS reported the expected image digest for each task. Both containers logged `/proc/mounts`, which showed a root overlay backed by Docker's host storage. Both wrote to `/tmp`. The lowest measured free space was 202,622,136 KiB of 209,637,356 KiB. Each probe uploaded and downloaded a single file, then recursively copied a two-file directory through S3. SHA-256 matched for the returned single file and both recursive files, including a path containing spaces. The driver also matched each logged hash to the expected canary payload derived from that job ID. The shared `scratch-canary/` prefix held six objects totaling 264 bytes before cleanup.

The registered definitions and submitted jobs matched §3 on the two image pins, stack task role, CloudWatch destination, and absence of host mounts. Each requested 1 vCPU and 1,024 MiB. Transport used a 300-second timeout. The retry strategy in both definitions and submissions had two total attempts, with RETRY for `Host EC2*` only and EXIT for other outcomes. The submitted command, environment and timeout overrides matched Batch's job descriptions. The local retry simulation passed for qualifying host loss and the one-retry bound. The AWS profile specifies `maxRetries=0` and `maxSpotAttempts=2`.

### Failure and timeout

| Probe | Batch job ID | Attempt timeout | Terminal status | Attempts | Container elapsed |
| --- | --- | ---: | --- | ---: | ---: |
| Deliberate `exit 1` | `c85a1c5d-4a09-4fa1-ba52-fbc37fbab34f` | 120 s | FAILED, exit 1 | 1 | 0.116 s |
| `sleep 120` | `73a91042-967b-482c-8b36-d0245b161fbf` | 60 s | FAILED, exit 137 | 1 | 95.535 s |

CloudWatch captured each probe's start marker. Batch reported `Job attempt duration exceeded timeout` for the second probe. Both jobs reached terminal state without resubmission. [AWS job timeouts](https://docs.aws.amazon.com/batch/latest/userguide/job_timeouts.html)

### Live shutdown and scale-to-zero

The shutdown script started at 23:51:46 UTC with one RUNNING sleep probe and one PENDING probe that depended on it. AWS accepted `cancel-job` for the PENDING job and `terminate-job` for the RUNNING job. Batch reported `Dependent Job failed` for the PENDING job after terminating its prerequisite. The PENDING job never started a container. [AWS Batch CancelJob](https://docs.aws.amazon.com/cli/latest/reference/batch/cancel-job.html)

| Probe | Batch job ID | State at shutdown | Script action | Terminal status | Attempts |
| --- | --- | --- | --- | --- | ---: |
| Queued canary | `b0f863a8-66b3-43f9-a5f1-a16f83adbfeb` | PENDING | `cancel-job` | FAILED, dependent job failed | 0 |
| Live sleep | `207522fa-dec9-47f2-86df-df58b05042f9` | RUNNING | `terminate-job` | FAILED, operator termination, exit 137 | 1 |

The script finished successfully at 23:55:15 UTC after 3 minutes 29 seconds. Each qualifying poll found a disabled queue with SUBMITTED, PENDING, RUNNABLE, STARTING and RUNNING empty. The script waited 60 seconds between polls.

| Poll start (UTC) | Active jobs | Desired vCPUs | ECS ACTIVE / DRAINING | EC2 pending / running | Worker volumes | Worker interfaces / public IPv4s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 23:54:03 | 0 | 0 | 0 / 0 | 0 / 0 | 0 | 0 / 0 |
| 23:55:09 | 0 | 0 | 0 / 0 | 0 / 0 | 0 | 0 / 0 |

The worker was confirmed terminated after **7.08 elapsed instance-minutes** from EC2 launch to the successful Auto Scaling termination record. Cleanup removed six canary objects and verified an empty prefix, removed the temporary canary grant, and deregistered both probe definitions. No OAuth2 throttle occurred during the sequential rerun. Private evidence is in `~/tethys-aws-scratch/stage5b/sequential-polling-2026-12-12/`. Estimated cumulative Stage 5B spend is **under $0.05 of $2.00**. This completes the authorized Stage 5B probes. Stage 5C requires separate authorization. [Cost ledger](06_cost_ledger.md#12-december-2026--sequential-polling-rerun)

## Stage 5C all-mode validation

**13 December 2026 · Golden equivalence failed.** The fresh AWS run completed all 17 tasks and drained to zero. Layer 2 remains open because the AWS taxonomic results differ from the local golden for all three samples. No retry, resume, invalidation, edge-case run or teardown followed. [Stage 5C costs](06_cost_ledger.md#13-december-2026--stage-5c)

### Run and inputs

Session `bfa76834-d18a-43e3-87be-bbea12b88312` ran from 18:39:19 to 19:10:46 UTC (31m 27s, exit 0) on clean checkout `389a5fd`. The persistent external directory was `~/tethys-aws-scratch/stage5c/launch`. Neither launch nor checkout contained `conf/local.config`. Nextflow 26.04.4 loaded nf-amazon 3.9.2 and the single `awsbatch` profile in `us-west-2`. The external config selected the stack log group and added filesystem sampling. The private command used the following arguments, shown with placeholders for the absolute checkout and S3 locations.

```bash
AWS_PROFILE=tethys-batch NXF_VER=26.04.4 caffeinate -i nextflow run "$CHECKOUT" -profile awsbatch \
  -c "$STAGE5C/batch-ops.config" --mode all --skip_checkm2 true \
  --genomes_dir "$INPUT/genomes" --samplesheet "$INPUT/samplesheet.csv" \
  --kofam_db "$KOFAM_RELEASE" --pathway_db "$PATHWAY_OBJECT" \
  --outdir "$OUT" -work-dir "$WORK" -with-trace "$LAUNCH/all.trace.tsv"
```

All 12 private, encrypted objects (1,835,922,102 bytes) matched the frozen SHA-256 values and local byte counts before submission. For hash-only lock entries the size came from the hash-verified file. The upload preserved the top-level and nested assemblies, six mates and unchanged sheet-relative CSV under `inputs/prjna747117/`. The undated KOfam prefix used the locked archive ETag as release ID. It held only the archive and plaintext list. The external pathway file used `KEGG_v2024.8.22`.

The verifier logged both checksum successes and extracted the archive. The two scans staged the same release and distinct protein files. Both clustering and indexing staged the two frozen assemblies. Both published CDS files matched the corresponding producer outputs. The six profile wrappers staged the correct mate objects and the same index, whose work prefix contained 28 objects. Merge staged all six sample directories, including `mock A`. The downloaded inventory matched all 110 golden file paths, including six NetCDF artifacts. S3 also held 18 directory markers.

### Trace and worker measurements

Batch reported one successful attempt per job across two pinned definitions. The job descriptions matched the expected image, task role, log group, CPU, memory and timeout, with no host mounts. The retry limit was two total attempts with retry for `Host EC2*` and exit otherwise. The longest creation-to-start interval was 325.401 seconds, below the 20-minute inspection and 30-minute drain thresholds. The table uses trace `realtime` and `peak_rss`. Scratch is the largest working-directory sample per job, taken every 20 seconds and at task completion.

| Task | Batch job ID | Runtime | Peak RSS | Scratch KiB |
| --- | --- | ---: | ---: | ---: |
| VERIFY_KOFAM_DB (kofam_db) | `3a45e6aa-6bee-4b56-ad6e-3d4a9d492705` | 1m 26s | 18.7 MB | 9,109,548 |
| CLUSTER_SKANI (skani) | `e4b2c9bd-adb3-430b-aaef-63dc071da783` | 191ms | 3 MB | 6,288 |
| PRODIGAL_PYRO (GCF_020181455.1) | `802e6c9f-daf1-48cf-ba8b-842c11400440` | 6.2s | 144.8 MB | 10,052 |
| PRODIGAL_PYRO (GCF_020353915.1) | `39ee8dd4-09a8-48ec-aefe-358b78fd652d` | 9.2s | 106.1 MB | 6,512 |
| KOFAM_SCAN (GCF_020181455.1) | `65616cbc-1ca7-433f-9612-fae37935f37c` | 16m 56s | 229 MB | 9,241,512 |
| KOFAM_SCAN (GCF_020353915.1) | `1fe6befa-f7cc-44cc-90af-fe913749e40e` | 13m 18s | 153.1 MB | 9,233,024 |
| BUILD_MANIFEST (manifest) | `c3db20b1-76e9-47e6-8078-30e0f53ada8c` | 119ms | 3.1 MB | 6,348 |
| CONCAT_KOFAM (concat_kofam) | `22e36f19-2491-41ee-9600-5059ff92f77f` | 146ms | 11.9 MB | 17,628 |
| TETHYS_PREPROCESS (preprocess) | `a021bc06-cd3c-4b91-8f2f-6c73733d5700` | 2.9s | 103.9 MB | 7,244 |
| TETHYS_INDEX (index) | `cf303ce0-1371-41bd-ac8a-35e40dbeb80d` | 9.9s | 319.8 MB | 19,464 |
| PROFILE_TAX (mock A) | `c02eb703-9a62-4d73-894f-0601eac1d229` | 1.7s | 213.2 MB | 99,544 |
| PROFILE_FUNC (mock A) | `f6d0211b-765c-444d-8104-d051f8f766ae` | 14.8s | 1.3 GB | 114,936 |
| PROFILE_TAX (mock-B) | `b89589ff-e3a1-4215-b5b3-f54d83c855a1` | 1.8s | 213.3 MB | 98,860 |
| PROFILE_FUNC (mock-B) | `9a65a214-e020-4cd0-abc8-07831501440c` | 13.8s | 1.3 GB | 113,364 |
| PROFILE_TAX (mock.C) | `2db60cb1-6893-4807-a881-ebbe957fd88c` | 1.8s | 213.3 MB | 99,320 |
| PROFILE_FUNC (mock.C) | `f7d38d91-90b8-4399-9ef9-562afd2083e6` | 14.9s | 1.3 GB | 114,584 |
| MERGE_ARTIFACTS | `0d742c4d-2250-4f8a-acf1-8434b755ebec` | 2.4s | 243.8 MB | 27,228 |

The two workers registered 8,192 CPU units each and 31,358 MiB (m6a) or 31,528 MiB (m6i). On the first worker ECS reported 7,168 units and 30,334 MiB remaining with verification assigned. Both roots were encrypted 200 GiB gp3 with deletion on termination. The fixture fits the disk budget even allowing 16 GiB for the system, images and logs, 26 GiB each for two concurrent scans (2 GiB archive, 8 GiB extracted and 16 GiB temporary space per scan), and 8 GiB for each of six other CPU slots. With 25% reserved, this requires 155 GiB rounded up. This allowance applies only to the frozen fixture.

Across 2,156 CloudWatch filesystem readings of the task directory and `/tmp` at startup, every two seconds and at completion, the lowest available space was **185,863,972 of 209,637,356 KiB (88.66% free)** during KOfam scanning. Peak sampled filesystem use was 22.67 GiB. Peak sampled task scratch was 8.81 GiB. No sample crossed the 25% floor. The sampling interval limits detection of shorter peaks.

### Drain and retained state

The shutdown script began at 19:10:46 UTC and returned 0 at 19:13:20. At 19:10:49 desired capacity was already zero but one EC2 worker, root volume and interface remained. The next two polls passed with the queue disabled and a 60-second wait between rounds.

| Poll start (UTC) | Active jobs | Desired vCPUs | ECS active / draining | EC2 workers | Volumes | Interfaces / public IPv4s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 19:12:00 | 0 | 0 | 0 / 0 | 0 | 0 | 0 / 0 |
| 19:13:10 | 0 | 0 | 0 / 0 | 0 | 0 | 0 / 0 |

Both observed instances left Auto Scaling, and direct checks found neither root volume nor worker interface. The queue remains disabled. The original work prefix (281 objects, including 17 exit records), inputs, references, published results and local session cache remain intact. The stack's existing work expiration is 30 days. Private evidence under `~/tethys-aws-scratch/stage5c/` includes `launch/all.trace.tsv`, `launch/.nextflow/`, `aws-results/` and `evidence/` with the command, effective config, object manifests, job records, logs, locator maps, audit and shutdown polls.

### Golden comparison

The repository virtual environment ran both requested `GatedAcceptanceTests` against the recorded trace and `stage5a/runs/golden-retry/all` versus `stage5c/aws-results`. Neither test skipped. Locator maps bound the frozen input and staged assembly paths to their assembly IDs and checksums, and each run's CDS paths to its own producer hashes. The test used the locked pathway SHA-256 and unchanged §6 tolerances.

- **PASS** `test_recorded_trace_matches_expected_logical_counts` counted 10 build tasks, three taxonomic and three functional profiles with the exact sample labels, one merge and zero CheckM2 tasks.
- **FAIL** `test_golden_vs_candidate_directory_equivalence` reported 59 mismatches across 17 files. There were 45 diagnostics in the three Sylph tables, 12 in taxonomic and sequence abundance Parquets and two in taxonomic NetCDFs. These are reported diagnostics, not a count of all differing cells. No build or functional output mismatch was reported.

The table shows local → AWS containment counts for both assemblies and taxonomic abundance for the first. All six containment numerators changed. For `mock A`, the first genome's abundance differed by 0.1139 against an allowed 0.004468.

| Sample | GCF_020181455.1 containment | GCF_020353915.1 containment | GCF_020181455.1 abundance |
| --- | --- | --- | --- |
| `mock A` | 12079/15435 → 12067/15435 | 8864/10625 → 8853/10625 | 44.5787 → 44.4648 |
| `mock-B` | 11538/15435 → 11517/15435 | 8579/10625 → 8567/10625 | 44.2077 → 44.0932 |
| `mock.C` | 12022/15435 → 11999/15435 | 8888/10625 → 8878/10625 | 45.5584 → 45.5028 |

The file and key diagnostics are in `evidence/gates.log`. At the Stage 5C checkpoint the cause remained unresolved. No scientific flags, inputs or acceptance bounds changed.

## Stage 5E resume and native repeatability

**PASS for the requested cache, native Sylph, S3, merge and shutdown checks.** The strict cross-architecture comparison and an additional pairwise Salmon check have exceptions detailed below. These results do not establish unrestricted cross-platform equivalence. [Cost and retention](06_cost_ledger.md#13-december-2026--stage-5e)

### Unchanged resume and S3 paths

On 13 December 2026 the driver used checkout `bbf7981` in `us-west-2`. Only documentation had changed since the Stage 5C run. The original command, launch directory, configuration, work keys and image digests were reused with `-resume bfa76834-d18a-43e3-87be-bbea12b88312`. The original trace was preserved. All 17 tasks were `CACHED` with their original hashes. The logical trace test passed with `TETHYS_TRACE_CACHED=true`. Batch history showed zero new jobs and the queue stayed disabled.

Adding a trailing slash to `--genomes_dir` again yielded the same 17 cached tasks, including both top-level and nested genomes. An absent `inde/` beside the published `index/` failed with exit 1 and `Missing S3 index directory`. Neither check submitted a job. All 110 published Stage 5C files matched the local comparison archive.

### Sylph 0.7.0 controls

The native repeat used the Stage 5C published index and six original mate objects. The three decompressed Sylph tables were byte-identical across AWS runs. A separate control ran the pinned Batch amd64 image under Docker Desktop emulation on Apple Silicon, with networking disabled and read-only mounts of the same reads and AWS-built `genomes.syldb`. The control used the workflow's eight threads and unchanged sketch and profile options. It reproduced every `golden-retry` field except the assembly locator carried by the AWS sketch.

| Sample | Assembly | Mac golden and emulated control | Native AWS 5C and 5E | Native decrease, percentage points |
| --- | --- | ---: | ---: | ---: |
| `mock A` | GCF_020181455.1 | 12079/15435 | 12067/15435 | 0.07775 |
| `mock A` | GCF_020353915.1 | 8864/10625 | 8853/10625 | 0.10353 |
| `mock-B` | GCF_020181455.1 | 11538/15435 | 11517/15435 | 0.13605 |
| `mock-B` | GCF_020353915.1 | 8579/10625 | 8567/10625 | 0.11294 |
| `mock.C` | GCF_020181455.1 | 12022/15435 | 11999/15435 | 0.14901 |
| `mock.C` | GCF_020353915.1 | 8888/10625 | 8878/10625 | 0.09412 |

The difference follows the emulated versus native execution environment with the reads, genome sketch, image and options held fixed. This experiment does not identify the underlying processor or emulator mechanism. The last column divides the difference in hits by sketch size and multiplies by 100. Relative to Mac hits, the decreases were 0.099–0.191%.

The comparator now treats `True_cov` as continuous and checks `NA` positions exactly. The strict Mac-to-AWS comparison still fails with 45 Sylph, 12 Parquet and two NetCDF diagnostics, all taxonomic. All six coverage differences exceed the numeric bound. There were no build or functional diagnostics. The [§6 rules](02_aws_batch_spec.md#6-layer-2-acceptance--functional-equivalence) retain exact containment counts and the existing continuous limits. No analytical setting changed.

### Scope of the numerical checks

| Comparison | Result |
| --- | --- |
| Native AWS 5C vs 5E, taxonomy | Exact across three decompressed Sylph tables, 12 labeled Parquets and two labeled NetCDFs. |
| Each AWS run vs the designated `golden-retry`, functional outputs | Both passed all 45 Parquets and four NetCDFs under the existing Salmon cell, read mass and rank criteria. |
| Additional AWS 5C vs 5E comparison of all 66 profile and artifact files | One functional cell exceeded the bound when using 5C as the reference. No other mismatch was reported. |

The exception was `mock A`, genome `GCF_020181455.1`, gene `NZ_CP084014.1_76` in `gene_abundances.genomes.number_of_reads.parquet`. Against 5C (0.422 reads), 5E (0.435) differed by 0.013 reads, exceeding 0.012844. Against the calibration reference (0.423), the deviations were 0.001 and 0.012 reads, both within 0.012846. The respective sample totals were 21,887.986, 21,887.983 and 21,887.989 reads. The extra pairwise comparison failed even though each run passed the prescribed primary-reference check. The Salmon bounds are unchanged.

### Standalone modes and invalidation

All runs used `--skip_checkm2 true`. Standalone profile used an explicit S3 URI for each mate, a trailing slash on the published `--index_dir`, and fresh prefixes `results/stage5e-profile/` and `work/stage5e-profile/`. The following tests resumed that profile session. Both standalone merges used the same published directories and explicit index.

| Case | Cached | Fresh Batch jobs | Observed result |
| --- | ---: | ---: | --- |
| Three-sample profile | 0 | 7 | Three taxonomic and three functional tasks, one merge. Seven-task trace gate passed. |
| Reduce to `mock A` | 2 | 1 | Both profile hashes reused. Only merge ran. All six NetCDFs contained just `mock A` despite all six old sample directories remaining. |
| Standalone merge | 0 | 1 | All three published samples returned in every file. |
| Repeat standalone merge | 0 | 1 | `cache (params.mode != 'merge')` forced another fresh merge. Both merges reproduced all six original datasets. |
| Isolated index copy, `mock A` | 0 | 3 | Two profiles and merge created a separate baseline. |
| Unchanged copy | 3 | 0 | Same hashes for both profiles and merge. |
| Same key, changed nested file | 0 | 3 | Fresh profiles and merge. All six files contained just `mock A`. |

The selective merge preserved the values on all shared coordinates. The two feature files dropped 38 features with no signal for `mock A`, leaving 1,466. On the isolated copy, one appended newline changed `logs/sylph_genomes_sketcher.o` from one byte to two. Both Nextflow hash dumps showed the same 28 revision entries with only that entry changed. The tax hash changed from `07/57311f` to `bc/c6f630`, function from `a5/0983aa` to `bb/5b3be0` and merge from `cd/d38577` to `46/95a979`. The published Stage 5C index remained intact throughout these tests.

### Drain, tests and retention

All 16 Batch jobs succeeded in one attempt each with exit 0. Two native x86_64 m6a.2xlarge workers served the queue. Job records matched the pinned image, role, resources, timeout and retry rules. Staging wrappers matched the expected mate pairs and index. The longest creation-to-start interval was 268.931 seconds, below both stop thresholds. Across 266 filesystem samples the minimum free fraction was 97.08% and the largest recorded task scratch was 114,936 KiB.

Shutdown began at 20:46:39 UTC. At 20:47:51 desired capacity was zero but one EC2 worker remained. The next two rounds passed with a 60-second wait between checks. Direct checks also found neither observed worker in Auto Scaling and no remaining root volumes or interfaces.

| Poll start UTC | Queue | Active jobs | Desired vCPUs | ECS active / draining | EC2 | Volumes | Interfaces / public IPv4s |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20:49:01 | DISABLED | 0 | 0 | 0 / 0 | 0 | 0 | 0 / 0 |
| 20:50:11 | DISABLED | 0 | 0 | 0 / 0 | 0 | 0 | 0 / 0 |

After drain, `.venv/bin/python -m unittest discover -s tests -v` passed **54 tests, zero skips** in 148.497 seconds. The four gates used the frozen fixture, the original local `golden-retry` and local candidate, the 17-task AWS cached trace and `TETHYS_AWS_LIVE_ACCEPTANCE=1`. The live `test_live_aws_batch_scale_to_zero_evidence` passed. The separate full AWS profile comparison returned the single Salmon failure above.

Cleanup removed 717 work objects, 260 result objects including the isolated copy, and 11 fixture objects under `inputs/prjna747117/` (438,098,902 bytes total). All three prefixes were empty afterward. Both KOfam objects and the pathway database matched their locked SHA-256 values. The original stack, disabled queue, zero-capacity compute environment and two pinned private images remain. Private commands, traces, job descriptions, comparisons and shutdown evidence are under `~/tethys-aws-scratch/stage5e/`. The local archives remain available for review. Deleting S3 work ended the ability to resume these sessions from their cloud outputs.
