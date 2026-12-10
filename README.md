# tethys-nf

Tethys-nf is a Nextflow workflow for building gene catalogues from assembled genomes and profiling short-read metagenomes. It clusters input genomes (Skani), calls genes (Pyrodigal), assigns KO annotations (PyKOfamSearch or KOfamScan), optionally runs CheckM2 quality assessment, generates the *tethys* index, and finally performs taxonomic and functional profiling, emitting merged tables and NetCDF summaries.

## Installation

Tethys-nf requires Linux, Java 17 or newer, and Nextflow `26.04.0` or newer. Pipeline tasks can run either in Micromamba-managed Conda environments or in local Docker images.

Install system packages on Ubuntu or Debian:

```
sudo apt-get update
sudo apt-get install -y curl wget git unzip pigz default-jre docker.io
sudo systemctl enable --now docker
sudo usermod -aG docker "$USER"
```

Install system packages on Fedora, RHEL, or Rocky Linux:

```
sudo dnf install -y curl wget git unzip pigz java-17-openjdk docker
sudo systemctl enable --now docker
sudo usermod -aG docker "$USER"
```

Log out and back in after adding yourself to the `docker` group.

Install Nextflow:

```
export NXF_VER=26.04.0
curl -s https://get.nextflow.io | bash
mkdir -p "$HOME/.local/bin"
mv nextflow "$HOME/.local/bin/"
export PATH="$HOME/.local/bin:$PATH"
nextflow -version
```

Clone this repository:

```
git clone <tethys-nf-repository-url> tethys-nf
cd tethys-nf
```

### For Micromamba/Conda execution, install Micromamba:

```
curl -Ls https://micro.mamba.pm/install.sh | bash
source ~/.bashrc
micromamba --version
```

Run with `-profile conda,linux`. Nextflow creates per-process environments from `envs/build.yml`, `envs/tethys.yml`, and `envs/checkm2.yml`.

### For Docker execution, build the local images:

```
docker build -f docker/Dockerfile.build -t tethys-nf-build:latest .
docker build -f docker/Dockerfile.tethys -t tethys-nf-tethys:latest .
docker build -f docker/Dockerfile.checkm2 -t tethys-nf-checkm2:latest .
```

Run with `-profile docker,linux`.

The full tutorial repeats these installation steps and then walks through a human gut mock community dataset.

## Quickstart

- Build database + profile + merge (all):

```
nextflow run . -profile conda,linux -resume \
  --mode all \
  --genomes_dir /path/to/genomes \
  --samplesheet /path/to/samplesheet.csv \
  --outdir ./results \
  --kofam_db /central/kofam \
  --checkm2_db /central/checkm2 \
  --pathway_db /central/kegg/pathway.pkl.gz
```

- Profile-only with a prebuilt index:
```
nextflow run . -profile conda,linux -resume \
  --mode profile \
  --samplesheet /path/to/samplesheet.csv \
  --index_dir /central/tethys/<catalog>/index \
  --outdir ./results
```

> On macOS hosts, swap `linux` for `mac` in the profile string.

> Requires Nextflow `26.04.0` or newer (the pipeline uses static typing).

The recommended read input is a CSV samplesheet with columns `sample_id,fastq_1,fastq_2`. The legacy `--reads "/path/*_{R1,R2}.fastq.gz"` glob remains available for compatibility, but is deprecated.
Use a unique sample ID per row and distinct files for the two mates. Sample IDs may contain spaces. They are used as directory names and cannot contain path separators or glob characters.

The `all` and `profile` modes merge tables from the current workflow run. Use `--mode merge --outdir ./results` to rebuild artifacts from published profile tables. Pass `--index_dir` if the index lives outside the output directory so merge can detect which table groups are optional.

## AWS Batch validation

The [AWS Batch operating spec](docs/aws_migration/02_aws_batch_spec.md#3-one-queue-ec2-operating-specification) defines the validation gates. Run the macOS driver with Java 21, Nextflow 26.04.4 and credentials that will last through the stage. The operator commands below assume Bash, AWS CLI v2, Docker Buildx, and `jq`. The shutdown script also uses `perl`, which is available on macOS.

### Provision the validation stack

Use these commands during an authorized deployment. Select at least two public subnets in different Availability Zones in the **default VPC** in `us-west-2`. Check that each has public IPv4 auto-assignment, a default route through the internet gateway, and working VPC DNS with DNS support and hostnames enabled. Identify each effective route table, including the main route table for subnets without an explicit association. If those tables already use an S3 gateway endpoint, pass its ID and verify its policy allows the validation bucket and the ECR layer downloads backed by S3. If needed, associate the remaining tables with that endpoint before deployment.

Set `CHECKOUT` to the absolute repository path and `LAUNCH` to a persistent absolute directory outside it. Set `ACCOUNT_ID`, `STACK`, `VALIDATION_ID`, `BUCKET_NAME`, `VPC_ID`, `PUBLIC_SUBNET_IDS` and `WORKER_ROUTE_TABLE_IDS` in your local shell. Use comma-separated subnet and route table IDs, a unique bucket name and a dedicated stack name. Set `ECR_PREFIX` if you need a different repository prefix. Set `S3_ENDPOINT_ID` when reusing an endpoint. Use a provisioning identity for deployment and fixture upload.

```bash
export AWS_DEFAULT_REGION=us-west-2 AWS_PAGER=""
test "$(aws sts get-caller-identity --query Account --output text)" = "$ACCOUNT_ID" &&
  aws cloudformation deploy --region us-west-2 \
    --template-file "$CHECKOUT/infra/awsbatch/stack.yaml" --stack-name "$STACK" \
    --capabilities CAPABILITY_IAM \
    --parameter-overrides "BucketName=$BUCKET_NAME" "ValidationId=$VALIDATION_ID" \
      "RepositoryPrefix=${ECR_PREFIX:-tethys-validation}" "VpcId=$VPC_ID" \
      "PublicSubnetIds=$PUBLIC_SUBNET_IDS" "WorkerRouteTableIds=$WORKER_ROUTE_TABLE_IDS" \
      "ExistingS3EndpointId=${S3_ENDPOINT_ID:-}" \
      "RootVolumeGiB=${ROOT_VOLUME_GIB:-200}" "WorkRetentionDays=${WORK_RETENTION_DAYS:-30}"

stack_outputs=$(aws cloudformation describe-stacks --region us-west-2 --stack-name "$STACK" \
  --query 'Stacks[0].Outputs' --output json)
stack_output() {
  jq -er --arg key "$1" '.[] | select(.OutputKey == $key) | .OutputValue' <<< "$stack_outputs"
}
BUCKET=$(stack_output DataBucketName)
```

Grant the stack's `DriverPolicyArn`, `ImagePushPolicyArn` and `ShutdownPolicyArn` to the respective operator identities. Keep the provisioning identity separate. The shutdown policy can change the dedicated queue. Batch authorizes cancel and terminate against individual job ARNs, so the script checks the stack's queue association and discovers job IDs through that queue.

Price the stage against the **$50 cumulative validation ceiling** and allow time for drain. Batch can exceed the 8-vCPU maximum by one worker. Follow the spec's disk calculation with a 25% free-space reserve and increase `ROOT_VOLUME_GIB` before deployment if 200 GiB is insufficient. Set work retention to cover the full validation and resume window. The bucket expires `work/` after 30 days by default and retains inputs, references and results. CloudFormation retains the bucket on stack deletion.

### Build and push the three images

Use the three already-built amd64 base images from the local golden run. Set `BASE_BUILD`, `BASE_TETHYS` and `BASE_CHECKM2` to their local tags after checking the image IDs against the recorded bases. Run in Bash with the image-push identity. Use a unique `IMAGE_TAG` for each new set of images and save the build evidence outside the checkout.

```bash
export IMAGE_TAG="$VALIDATION_ID"
mkdir -p "$LAUNCH/image-evidence"
build_uri=$(stack_output BuildRepositoryUri)
tethys_uri=$(stack_output TethysRepositoryUri)
checkm2_uri=$(stack_output CheckM2RepositoryUri)
aws ecr get-login-password --region us-west-2 |
  docker login --username AWS --password-stdin "${build_uri%%/*}"

push_image() (
  set -euo pipefail
  base=$1 uri=$2 evidence="$LAUNCH/image-evidence/$3"
  docker image inspect "$base" > "$evidence.base.json"
  test "$(jq -er '.[0] | .Os + "/" + .Architecture' "$evidence.base.json")" = linux/amd64
  docker buildx build --platform linux/amd64 --load --build-arg "BASE_IMAGE=$base" \
    --iidfile "$evidence.iid" -f "$CHECKOUT/docker/Dockerfile.awsbatch" \
    -t "$uri:$IMAGE_TAG" "$CHECKOUT" >&2
  docker run --rm "$uri:$IMAGE_TAG" cat /opt/tethys/inventory/conda.json > "$evidence.conda.json"
  docker run --rm "$uri:$IMAGE_TAG" cat /opt/tethys/inventory/pip.json > "$evidence.pip.json"
  docker push "$uri:$IMAGE_TAG" >&2
  digest=$(aws ecr describe-images --region us-west-2 --repository-name "${uri#*/}" \
    --image-ids "imageTag=$IMAGE_TAG" --query 'imageDetails[0].imageDigest' --output text)
  [[ $digest =~ ^sha256:[a-f0-9]{64}$ ]]
  docker buildx imagetools inspect --format '{{json .Image}}' "$uri@$digest" > "$evidence.platform.json"
  jq -e '.os == "linux" and .architecture == "amd64"' "$evidence.platform.json" >/dev/null
  printf '%s\n' "$uri@$digest" | tee "$evidence.image"
)

push_image "$BASE_BUILD" "$build_uri" build &&
  push_image "$BASE_TETHYS" "$tethys_uri" tethys &&
  push_image "$BASE_CHECKM2" "$checkm2_uri" checkm2
```

### Launch and resume from the laptop

Retain the `.nextflow` cache in `LAUNCH`. Keep the directory free of `conf/local.config` and use a clean `NXF_HOME` without user overrides. Make Nextflow 26.04.4 and `nf-amazon` 3.9.2 available in that `NXF_HOME`. Switch to the driver identity and load the stack outputs and pinned digests. Stage the fixture under `inputs/<fixture>/` with its genomes, reads and samplesheet. Stage the frozen releases under `references/<tool>/<release>/`. The KOfam prefix must contain `profiles.tar.gz` and `ko_list`. Export `TETHYS_KOFAM_PROFILES_SHA256`, `TETHYS_KOFAM_KO_LIST_SHA256`, `TETHYS_PATHWAY_DB_SHA256` and `TETHYS_CHECKM2_SHA256` from the frozen reference manifest before an all or build run. Use the verified packaged pathway database or supply the same frozen file explicitly as below.

```bash
cd "$LAUNCH"
export NXF_VER=26.04.4 NXF_HOME="$LAUNCH/nextflow-home"
export TETHYS_AWS_QUEUE="$(stack_output JobQueueArn)"
export TETHYS_AWS_JOB_ROLE="$(stack_output JobRoleArn)"
export TETHYS_AWS_BUILD_IMAGE="$(cat image-evidence/build.image)"
export TETHYS_AWS_TETHYS_IMAGE="$(cat image-evidence/tethys.image)"
export TETHYS_AWS_CHECKM2_IMAGE="$(cat image-evidence/checkm2.image)"
printf "aws.batch.logsGroup = '%s'\n" "$(stack_output BatchLogGroupName)" > batch-ops.config
nextflow -c batch-ops.config config "$CHECKOUT" -profile awsbatch -flat > effective.config

WORK="s3://$BUCKET/work/$VALIDATION_ID"
OUT="s3://$BUCKET/results/$VALIDATION_ID"
INPUT="s3://$BUCKET/inputs/$FIXTURE_ID"

run_batch() {
  caffeinate -i nextflow -c batch-ops.config run "$CHECKOUT" -profile awsbatch -w "$WORK" \
    --outdir "$OUT" "$@"
}

all_inputs=(--mode all --genomes_dir "$INPUT/genomes" --samplesheet "$INPUT/samplesheet.csv"
  --kofam_db "$KOFAM_S3_PREFIX" --checkm2_db "$CHECKM2_S3_OBJECT" --pathway_db "$PATHWAY_S3_OBJECT")
run_batch "${all_inputs[@]}" -with-trace all.trace.tsv
```

Set `FIXTURE_ID` and the three reference URI variables to the uploaded locations before launch. For the cheap validation stage, replace `--checkm2_db "$CHECKM2_S3_OBJECT"` with `--skip_checkm2 true`. Omit `--pathway_db` when using the verified packaged file. Use `--mode build` and drop the samplesheet to build an index only. Use a separate work and output prefix for each fresh stage.

To profile against a previously published index, set `INDEX_S3` to its full S3 URI. To re-merge published profiles, use their existing output prefix.

```bash
run_batch --mode profile --samplesheet "$INPUT/samplesheet.csv" --index_dir "$INDEX_S3" \
  -with-trace profile.trace.tsv
run_batch --mode merge --index_dir "$INDEX_S3" -with-trace merge.trace.tsv
```

For an unchanged resume, get the original session ID from `nextflow log` in the same launch directory. Keep the checkout, digests, inputs, S3 object metadata, output and work prefixes, and the original mode and options. Standalone merge runs a fresh merge even with resume enabled.

```bash
nextflow log
run_batch "${all_inputs[@]}" -resume "$SESSION_ID" -with-trace all-resume.trace.tsv
```

### Drain and verify scale-to-zero

Monitor queue progress and spend from the laptop. At 20 minutes with no RUNNABLE progress, check the job status reason, queue and compute environment health, ECS capacity and Spot supply. Drain if unresolved at 30 minutes, if startup failures persist, or if the stage would exceed its spend or wall-clock limit. Use AWS Budgets alerts alongside live spend monitoring.

Stop the Nextflow driver and verify it has exited before draining. Run the same check after normal completion. Use the shutdown identity and save the evidence in the persistent launch directory.

```bash
set -o pipefail
"$CHECKOUT/infra/awsbatch/emergency-shutdown.sh" "$ACCOUNT_ID" "$STACK" 1800 \
  2>&1 | tee "$LAUNCH/shutdown-$(date -u +%Y%m%dT%H%M%SZ).log"
```

A successful run records two zero-capacity polls one minute apart with the queue disabled, jobs terminal, no ECS/EC2 workers, and no worker volumes or public IPv4 remaining. On failure, keep the queue disabled, inspect the logged jobs or worker IDs, and rerun the scoped drain. Escalate continuing worker costs to the owner. Preserve the work prefix and local cache through resume verification. Re-enable only for the next authorized stage with the shutdown identity.

```bash
test "$(aws sts get-caller-identity --query Account --output text)" = "$ACCOUNT_ID" &&
  aws batch update-job-queue --region us-west-2 --job-queue "$(stack_output JobQueueArn)" --state ENABLED
```

After validation, clean up validation-only images, retained S3 objects and stack resources according to the agreed retention period. Export any evidence needed for sign-off first.

## Tutorial

For a full Linux walkthrough using a human gut mock community, including installation, data download, Micromamba and Docker execution, and an optional real-stool extension, see [TUTORIAL.md](TUTORIAL.md).

## Environment Setup

- Recreate the per-process Conda envs (micromamba recommended):

```
micromamba install -f envs/build.yml -y
micromamba install -f envs/tethys.yml -y
micromamba install -f envs/checkm2.yml -y
```

- Lock environments for reproducibility (requires `conda-lock` ≥2.5):

```
conda-lock lock --kind micromamba \
  --file envs/build.yml --file envs/tethys.yml --file envs/checkm2.yml
```

  Commit the generated `.conda-lock/*.yml` files so CI and collaborators share identical dependency stacks.

## Databases

- KOfamScan DB: set `--kofam_db` or auto-loaded `conf/local.config`; required for KO annotation.
- Annotation backend: KOfamScan runs by default for compatibility with current KOfam metadata. Pass `--annotation_backend pykofamsearch` only if your installed PyKOfamSearch version supports your KOfam database.
- CheckM2 DB: set `--checkm2_db` or `$CHECKM2DB`. If missing, the pipeline runs `checkm2 database --download --path <dir>` to fetch it.
- Sylph database: built into the index at `index/database/genomes.syldb`.

## Example Dataset

- Instructions for preparing a minimal validation dataset live in `examples/README.md`. Download or subsample the genomes and reads into `examples/mini/` before running the commands below.
- Run the workflow end-to-end on the example data:

```
nextflow run . -profile conda,linux -resume \
  --mode all \
  --genomes_dir examples/mini/genomes \
  --samplesheet examples/mini/samplesheet.csv \
  --outdir ./results-mini \
  --skip_checkm2 \
  -with-report examples/mini/report.html
```

- Run the automated checks with `python -m unittest discover -s tests -v`. CI exercises Nextflow with lightweight command fixtures and checks the production merge against small Parquet tables. The example run above exercises the installed profiling tools and databases.

## Outputs

- Sample specific under `${outdir}/profile`:
  - Taxonomy: `taxonomic_abundance.genomes.parquet/tsv.gz`, `taxonomic_abundance.genome_clusters.*`, and corresponding `sequence_abundance.*`.
  - Functional:
    - Feature abundances: `feature_abundances.{genomes,genome_clusters}.{number_of_reads,tpm}.*`
    - Feature prevalence: `feature_prevalence{,-binary,-ratio}.{genomes,genome_clusters}.*`
    - Gene abundances (genomes): `gene_abundances.genomes.{number_of_reads,tpm}.*`
    - Pathway abundances: `pathway_abundances.{genomes,genome_clusters}.{number_of_reads,tpm,coverage}.*`
- Merged NetCDFs under `${outdir}/artifacts`:
  - `taxonomic_abundance.{genomes,genome_clusters}.nc`
  - `feature.{genomes,genome_clusters}.nc`
  - `pathway.{genomes,genome_clusters}.nc`

## Portability

- All local helpers run via `python bin/...` to avoid executable-bit issues.
- Conda envs per phase in `envs/` with `h5netcdf` for NetCDF writing.

## Config

- For machine-local defaults, copy `conf/local.config.example` to `conf/local.config` and adjust paths. The file is optional and is auto-loaded when present.
- Troubleshooting highlights:
  - **Database provisioning** – Run `python bin/tethys-download-kofam-db.py` and `checkm2 database --download --path <dir>` ahead of time on shared clusters to avoid repeated downloads inside jobs.
  - **External tools** – `tethys-index`/`profile-*` auto-discover `salmon`, `samtools`, and `sylph` on `PATH`. Override with `--salmon_executable`, `--samtools_executable`, or `--sylph_executable` when needed.
  - **Paired-end validation** – The profilers now error early if R1/R2 inputs are missing or mismatched; double-check glob patterns and filenames before launching large runs.
