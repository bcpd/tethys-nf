# 00 — Scope, Constraints, and Acceptance Criteria

## Objective
Extend this mature metagenomics Nextflow pipeline to execute on AWS Batch (EC2-backed) while preserving its existing scientific behavior, CLI/config interfaces, analytical defaults, and local/HPC execution profiles.

## Baseline Environment (fill in before audit)
- Baseline Git tag: `pre-aws-baseline`
- Migration branch: `feat/aws-batch`
- Pinned Nextflow version: `26.04.4`
- Existing working profile(s): `docker, conda, linux, mac`
- Local development host: macOS Apple Silicon (ARM64);
- AWS budget constraint: $99 total credits ($50 max development/validation authorization; $0 continuous idle compute/networking cost)

## AWS Batch v1 scope amendment

The owner deferred CheckM2 for AWS Batch v1. At `pre-aws-baseline`, `docker/Dockerfile.checkm2` installs `checkm2==1.0.1`, whose pinned scikit-learn dependency fails to build with the tagged Python environment. A separate post-migration PR will supersede CheckM2 with CheckM 1.4+. Every Batch mode requires `--skip_checkm2 true` at preflight, before any job submission. Stages 5A and 5B cover two amd64 images, `build` and `tethys`, including their builds, probes and private ECR deployment. Local and HPC profiles retain their existing CheckM2 defaults and module behavior.

## In Scope
1. Layer 1 (Infrastructure correctness): AWS Batch (EC2), S3 inputs/references/work/outputs, container registry access & CPU architecture compatibility, schedulable CPU/RAM & EBS scratch sizing, Spot/task retry & timeout policies, job cancellation/termination, and clean scale-to-zero.
2. Layer 2 (Functional equivalence): Preserving existing local/HPC profiles and verifying equivalent outputs, sample identities/multiplicities, multi-sample channel semantics, and `-resume` behavior across local and AWS Batch runs.

## Out of Scope (Strict Prohibitions)
- Scientific methodology review, algorithmic changes, parameter/default tuning, or statistical re-validation (Layer 3).
- Replacing or adding bioinformatics tools, or changing reference database versions to save cloud costs.
- Unrelated DSL2 modernization, dependency upgrades, or cosmetic refactoring.
- Premature infrastructure complexity (do not assume multi-queue layouts, NVMe init scripts, Fusion/Wave, or public S3 buckets unless justified by repository evidence).

## Tool & Reference Database Constraints
- This pipeline uses custom/nonstandard bioinformatics tools and resources (potentially including GTDB or GTDB-derived files).
- Do NOT assume conventional tools (Kraken2, Bracken, MetaPhlAn, HUMAnN) or conventional resource footprints.
- Derive all packaging, container, binary/script, memory, and storage requirements strictly from repository evidence.

## Primary Acceptance Criterion
Given the same test inputs and reference resources, `-profile awsbatch` completes cleanly, scales back to 0 active EC2 instances, and produces functionally equivalent outputs to the `pre-aws-baseline` reference run (exact match on sample IDs/counts; pre-agreed tolerances on floating-point/nondeterministic outputs), while existing profiles continue passing unchanged.
