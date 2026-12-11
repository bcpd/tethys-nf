# Stage 5A and §4 local validation

10 December 2026, America/Vancouver. Scope is the local preflight and the frozen golden comparison in [the Batch specification](02_aws_batch_spec.md). AWS API calls, CloudFormation deployments, and AWS charges for this run were zero. Images were built in Docker Desktop and were never pushed. Sections 5B–5E require separate owner authorization.

## Revisions and runtime

| Item | Recorded value |
| --- | --- |
| Tagged baseline | `pre-aws-baseline` at `730b5b600edcd7ddb6c65af33b74537ae7798fab`. [Clean detached worktree](/Users/pedrodimitriu/.codex/worktrees/tethys-aws-stage5a/pre-aws-baseline) |
| Candidate | `feat/aws-batch` at `45350547b5cc12b7c30e0fbdf5da13f213407c60`, with the existing working-tree edits to `main.nf`, `conf/awsbatch.config`, and `tests/test_aws_portability.py`. [Recorded patch](/private/tmp/tethys-stage5a.B1jtqCig/evidence/candidate-working-tree.patch) |
| Candidate patch SHA-256 | `8e043f7c2fa2c7b2c15fd50e290823d71caaaba8d2d4c464ae8ca6ba2d4f6dc2` |
| Validation driver | Nextflow `26.04.4` build `12445`, Java `21.0.8`, bundled `nf-amazon@3.9.2`. [Versions and driver checksum](/private/tmp/tethys-stage5a.B1jtqCig/evidence/driver-version.txt) |
| Docker | Docker Desktop `29.7.2`, arm64 VM with `linux/amd64` emulation, 10 CPUs, initially 7.748 GiB RAM. A temporary 17 GiB VM allocation exposed 16.55 GiB to Docker for the 16 GiB index request. [Initial Docker info](/private/tmp/tethys-stage5a.B1jtqCig/evidence/docker-info.txt) · [Golden capacity](/private/tmp/tethys-stage5a.B1jtqCig/evidence/docker-info-golden-capacity.txt) |
| Host disk | At intake, 38 GiB free on the APFS data volume backing both Docker and `/private/tmp`. Docker's initial guest filesystem reported 420 GiB free. [Docker storage](/private/tmp/tethys-stage5a.B1jtqCig/evidence/docker-system-df.txt) · [Guest filesystem](/private/tmp/tethys-stage5a.B1jtqCig/evidence/docker-filesystem.txt) |

All source snapshots, downloads, references, commands, outputs, and logs are outside the original checkout. The requested report is the only repository file created during validation. Evidence root is [external scratch](/private/tmp/tethys-stage5a.B1jtqCig/evidence).

The fixture gate passed. Stage 5A remains open because CheckM2 could not be built from the tag. Layer 2 remains open because the two completed tagged `all` runs failed self-consistency. The candidate scientific workflow was held at that prerequisite. The existing candidate runtime and offline tests were exercised separately.

## Stage 5A local preflight

Stage 5A remains open. The frozen CheckM2 baseline image failed to build twice. Its `checkm2==1.0.1` requirement selects `scikit-learn==0.23.2`. Pip tries to build `numpy==1.17.3` in an isolated Python 3.9 build environment for scikit-learn and aborts at `NameError: name 'CCompiler' is not defined`. The tagged Dockerfile, Python pin, and scientific dependency specifications were preserved. The missing baseline prevents an exact CheckM2 derivative and its runtime probes. [First CheckM2 build](/private/tmp/tethys-stage5a.B1jtqCig/evidence/images/baseline-checkm2.build.log) · [Reproduction](/private/tmp/tethys-stage5a.B1jtqCig/evidence/images/baseline-checkm2.retry.log)

### Image IDs and amd64 manifests

All digests below are SHA-256 values from the local OCI image store. The index digest is Docker's image ID for these multi-manifest images. The amd64 digest identifies the runnable platform manifest. The public `mambaorg/micromamba:1.5.10` amd64 parent was `008e06cd8432eb558faa4738a092f30b38dd8db3137a5dd3fca57374a790825b`. Private registry resolution remains pending publication. [Public parent manifest](/private/tmp/tethys-stage5a.B1jtqCig/evidence/micromamba-source-manifest.json)

| Image | OCI index and local image ID | `linux/amd64` manifest |
| --- | --- | --- |
| Baseline build | `edc69946b17c461f9417be99075f806c9de66eb52469847eae82caf9c77ed24c` | `02ff8f021a97b93e4973639f4c9d63d4cd73f5743e20ecc3b0a044da94792ccd` |
| Baseline Tethys | `a95bef4bd3bfc1307c1394226892c0faf3da97b0db9dc5cdb6a54875cb4941e5` | `7cbd1eacdfc8695b67423caa3700823ba75ebeb29c9783acce9c448232f77792` |
| Batch build | `b2ed72b19ad39c47684d2f4eceb4b08c2189544892aadd5e3ccb60e468491fdf` | `0acc16213acf854093853a4f886e01d7d8585f7537cf05067597881330f993e0` |
| Batch Tethys | `f5b696cf14f6ac8896d186fc325053364c29e5ae06e8b215750dffe44568034c` | `a3e85098a2e162da67d696f752edcf5f814b5392d46926b5e80ffa78b0922720` |
| Baseline and Batch CheckM2 | Unavailable | Unavailable |

Both available derivatives retain the exact baseline filesystem layers, configured `mambauser`, and micromamba entrypoint. Their full scientific Conda and pip inventories match their respective baselines, including versions and Conda builds. Counts are 76 Conda and 24 pip entries for build, and 131 Conda and 27 pip entries for Tethys. The inventory sets overlap. [Package inventories and image manifests](/private/tmp/tethys-stage5a.B1jtqCig/evidence/images) · [Pair verification](/private/tmp/tethys-stage5a.B1jtqCig/evidence/images/verified-image-pairs.json)

### Image, helper, and configuration checks

| Check | Result |
| --- | --- |
| Entry point, identity, scratch, and wrapper tools | The available derivatives ran as `mambauser` without a mounted checkout and with container networking disabled. Bash, AWS CLI version reporting, `ps`, gzip/gunzip, tar, find, cut, tail, head, grep, wc, and tr were available. The probes wrote scratch files and performed a gzip and tar round trip. [Build](/private/tmp/tethys-stage5a.B1jtqCig/evidence/images/derivative-build.runtime.log) · [Tethys](/private/tmp/tethys-stage5a.B1jtqCig/evidence/images/derivative-tethys.runtime.log) |
| Scientific tools and imports | Skani, Pyrodigal, HMMER, KOfamScan, PyKOfamSearch, Salmon, Sylph, Samtools, and the Python analysis imports passed the executable or import probes. CheckM2 and DIAMOND execution remain blocked by the CheckM2 build. |
| B1 | The production `beforeScript` rendered for a path containing spaces. Its child Bash executed the eight tracked helpers from the actual images without a checkout mount. The build image also executed the downloader's `--help` separately. Python stdin, `-c`, `-m`, inline `PYTHONPATH`, and unrelated script dispatch passed. [Build helpers](/private/tmp/tethys-stage5a.B1jtqCig/evidence/images/derivative-build.b1.log) · [Tethys helpers](/private/tmp/tethys-stage5a.B1jtqCig/evidence/images/derivative-tethys.b1.log) |
| Pathway resource | `kegg_pathway_profiler/data/database.pkl.gz` is absent in both Tethys images. Both images loaded the same external publisher snapshot, which contains 482 modules. The external pickle and its origin are recorded below. |
| Configs and stack | Nine local profile combinations render identically after normalization of the checkout-local Conda cache directory. The Batch profile defines all 13 process selectors and their expected resources. The template defines one Spot queue and compute environment with 0/0/8 min/desired/max vCPUs, the specified instance families, ECS AL2023, encrypted 200 GiB gp3 root storage with delete-on-termination, worker and task roles, and the public-subnet/S3 gateway design. This was checked by parsing the template locally. [Config checks](/private/tmp/tethys-stage5a.B1jtqCig/evidence/config/preflight.log) · [Batch directives](/private/tmp/tethys-stage5a.B1jtqCig/evidence/config/awsbatch-process-directives.json) |
| AWS stub guard | `build`, `profile`, `merge`, and `all` each printed `AWS Batch refuses -stub-run in every mode` and exited before launching task wrappers. The unchanged test ran with outbound network restricted to loopback and the submit spy recorded zero requests. [Submit spy](/private/tmp/tethys-stage5a.B1jtqCig/evidence/stub-local-spy.log) · [Direct example](/private/tmp/tethys-stage5a.B1jtqCig/evidence/stub-all.direct.log) |
| Existing suites | Baseline 19 passed. Candidate 45 passed and four environment-gated tests skipped in the offline suite. The candidate suite was rerun with the repo virtualenv first on `PATH` so the Nextflow child processes used the same CI dependencies. [Baseline](/private/tmp/tethys-stage5a.B1jtqCig/evidence/baseline-unittest.log) · [Candidate](/private/tmp/tethys-stage5a.B1jtqCig/evidence/candidate-unittest-venv-path.log) |

## §4 frozen fixture and references

The owner approved use of ENA's full-quality split FASTQs for the three frozen accessions because NCBI's catalogue listed the full-quality `.sra` archives only on S3. The two RefSeq assemblies retain the requested top-level and nested layout. The original local KOfam directory was a stub. The search of accessible repositories, project and download directories, mounted volumes, declared DB locations, and package caches identified no compatible complete local KOfam profiles, CheckM2 `.dmnd`, or frozen FASTQ set. [Approved commands and byte counts](/private/tmp/tethys-stage5a.B1jtqCig/download-after-approval.sh) · [ENA metadata](/private/tmp/tethys-stage5a.B1jtqCig/evidence/download-metadata/ena.tsv)

All six source FASTQs matched the ENA compressed sizes and MD5s. Every source read matched its mate in original order. Source pair counts were 5,765,392 for `mock A`, 6,263,773 for `mock-B`, and 5,946,683 for `mock.C`. Seqtk v1.4 with seed 100 produced 500,000 pairs per sample, and `gzip -n` omitted filename and timestamp metadata. The existing `test_materialized_real_fixture_matches_frozen_spec` passed against the captured manifest, whose SHA-256 is `29289d934e3f107dacbd452d5ac1ec365b0fd2d5d01fc4b0a1cffa0f57933613`. [Fixture gate](/private/tmp/tethys-stage5a.B1jtqCig/evidence/gate-fixture.log) · [Fixture manifest and source accession metadata](/private/tmp/tethys-stage5a.B1jtqCig/evidence/fixture-manifest.json) · [Source byte hashes](/private/tmp/tethys-stage5a.B1jtqCig/evidence/fixture-source-hashes.json) · [Preparation tool versions](/private/tmp/tethys-stage5a.B1jtqCig/evidence/fixture-tools.txt)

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

The reference lock records the upstream object identifiers and checksums alongside the complete unpacked member list. The CheckM2 v2 archive matches the publisher's MD5, `f35c40f58efaf112d29fc187a88af6f5`. [Frozen lock](/private/tmp/tethys-stage5a.B1jtqCig/evidence/reference-lock.json) · [KOfam member manifest](/private/tmp/tethys-stage5a.B1jtqCig/evidence/kofam-members.sha256) · [External pathway source](https://github.com/jolespin/kegg_pathway_profiler/blob/da74ad35062d144b02a9a08e94c24171167ea5c2/data/database.pkl.gz) · [CheckM2 database v2](https://zenodo.org/records/5571251) · [GenomeNet KOfam](https://www.genome.jp/ftp/db/kofam/)

A standalone Sylph check with the tagged Tethys image detected both assemblies in each of the three frozen samples at the workflow's default thresholds. This confirms the fixture has a positive signal for the taxonomy gate. [Sylph command and results](/private/tmp/tethys-stage5a.B1jtqCig/runs/sylph-fixture-signal)

## §6 Layer 2 local equivalence

The CheckM2-enabled tagged build, candidate build, and corresponding comparator are blocked by the reproduced baseline image build failure. The first `--mode all --skip_checkm2 true` golden attempt exited in Nextflow's trace wrapper because `ps` was absent from the tagged build image. The retry mounts the verified derivative's `ps` and `libproc2.so.0` read-only for trace collection. It retains the tagged scientific images and uses a fresh output and work prefix. [First console log](/private/tmp/tethys-stage5a.B1jtqCig/runs/golden/console.log) · [First trace](/private/tmp/tethys-stage5a.B1jtqCig/runs/golden/trace.tsv) · [Trace utility hashes](/private/tmp/tethys-stage5a.B1jtqCig/evidence/trace-procps.sha256)

Both fresh tagged `docker,mac` runs exited zero. Each completed 17 tasks and published the same 110 relative file paths, including all six NetCDF artifacts with the exact three sample coordinates. Both assemblies reached indexing. Each run produced 2,848 annotation rows, two Sylph genome detections in each sample, and 15 functional Parquet files per sample. Input checks against the actual task directories confirmed the two distinct KOfam FAA inputs, each sample's correct two mate hashes, and the same staged index with a nonempty file revision list across all six profiling tasks. [Scientific checks and task inputs](/private/tmp/tethys-stage5a.B1jtqCig/evidence/golden-retry-vs-golden-repeat.json)

| Fresh tagged run | Nextflow session | Trace SHA-256 | Published SHA-256 inventory digest |
| --- | --- | --- | --- |
| `small_stonebraker` | `44966d7a-9999-47f3-94b1-4d1a226c1ed6` | `b35ed777b3e24d37f343648da836e50ced9716af78e20df79e598e2b89f41c21` | `dfaf45758a77c7c4fcf496bcdb857ecd445548924db87273df62dfdb60be79f5` |
| `suspicious_torvalds` | `3df5210f-5cf2-4086-b134-d726ffbf76f5` | `78ee65b7360b3e46f9c68ad02b306c2265d07c77db080f8fb1ea93ad41ed950d` | `320640a1c89cee2d4ed03a0bffb4d0ced36898a373559e55ea66dcf2154914c5` |

The run directories retain each command, effective config, session log, trace, per-file SHA-256 inventory, and outputs. [First completed tagged run](/private/tmp/tethys-stage5a.B1jtqCig/runs/golden-retry) · [Second completed tagged run](/private/tmp/tethys-stage5a.B1jtqCig/runs/golden-repeat)

### Baseline self-consistency and acceptance-test results

`GatedAcceptanceTests.test_golden_vs_candidate_directory_equivalence` failed when applied to the two tagged runs. The comparison checked 80 files or output groups and recorded the following findings. The candidate scientific workflow was held because the baseline failed the frozen requirements. [Unchanged comparator log](/private/tmp/tethys-stage5a.B1jtqCig/evidence/golden-retry-vs-golden-repeat.gate.log) · [Mismatch list, locator maps, and normalized fields](/private/tmp/tethys-stage5a.B1jtqCig/evidence/golden-retry-vs-golden-repeat.json)

| Finding | Evidence |
| --- | --- |
| Pyrodigal FASTA headers and manifest | Both runs used the same amd64 baseline image, assembly SHA-256, and Pyrodigal `-j 8 -p meta`. The nested `GCF_020353915.1` assembly produced 2,148 records in each `.faa` and `.ffn`. Sequences matched by stable FASTA record name. Twelve headers per file changed numeric `ID=` prefixes. For example, `NZ_CP084021.1_1` moved from `ID=2_1` to `ID=1_1`. Its changed `.ffn` hash also appears as a manifest provenance mismatch. All three gene calling files for `GCF_020181455.1` matched byte for byte. [Per-record differences](/private/tmp/tethys-stage5a.B1jtqCig/evidence/baseline-gene-calling-differences.txt) · [Per-file SHA-256](/private/tmp/tethys-stage5a.B1jtqCig/evidence/baseline-gene-calling-selfcheck.txt) |
| Quantification | The comparator reported out-of-tolerance fractional counts or TPM in 24 functional Parquet files and out-of-tolerance counts in four merged NetCDFs. For `mock A`, the feature `K00760` in `PSLC-00001` had fractional counts of `1.294` and `1.293`, beyond the allowed absolute difference of about `0.0001394`. The retained Salmon `quant.sf` files already differ, with identical target names and integer target lengths. TPM exceeds the frozen tolerance for 2,405 of 2,754 targets in `mock A`, 1,767 in `mock-B`, and 2,284 in `mock.C`. [Independent checks and raw quantification paths](/private/tmp/tethys-stage5a.B1jtqCig/evidence/golden-independent-verification.json) |
| MD5 verifier path handling | The comparator reported 60 missing files because it joined task-relative keys such as `build/tethys/index/config.json` to the index directory, duplicating the prefix. Resolving each key from its generating task directory matched all 30 listed MD5s per run, and the published copies also matched. [Independent MD5 verification](/private/tmp/tethys-stage5a.B1jtqCig/evidence/golden-independent-verification.json) |
| Trace verifier task identity | The unchanged trace gate failed on each trace because both `KOFAM_SCAN` tasks share the tag `kofam`. It collapses them by display name. The actual traces each contain 17 completed rows and two successful scans with independently verified, distinct FAA inputs. Both trace failures are preserved. [First trace gate](/private/tmp/tethys-stage5a.B1jtqCig/evidence/golden-retry.trace-gate.log) · [Repeat trace gate](/private/tmp/tethys-stage5a.B1jtqCig/evidence/golden-repeat.trace-gate.log) |

The separate tagged PyKOfamSearch 2025.9.5 probe reproduced `KeyError: 'enzyme_commission'` against the frozen `ko_list` immediately after HMM loading. The main workflow runs use the specified KOfamScan backend. [PyKOfamSearch evidence](/private/tmp/tethys-stage5a.B1jtqCig/runs/pykofam-local-check/console.log)

Docker Desktop's prior memory allocation and stopped state were restored after the tagged runs. Local images, references, and both complete tagged outputs were preserved. AWS deployment remains outside this validation run. [Docker restoration log](/private/tmp/tethys-stage5a.B1jtqCig/evidence/docker-capacity-restoration.log)
