# Running `tethys-nf` on AWS Batch

This guide walks through running `tethys-nf` on AWS in five steps:

1. One-time AWS setup (storage bucket, container storage, and a compute queue)
2. Building and uploading the two pipeline Docker images
3. Uploading your genomes, reads, and reference databases to S3
4. Launching (or resuming) the pipeline from your local computer
5. Stopping jobs and verifying 0 servers remain running when finished

---

## Before You Start

> **Important — Legacy `v1.0.0` Release Contract:** `-profile awsbatch` has **not** yet been migrated to the `v1.1` EMBL-EBI plain-text pathway engine (`modules_table.tsv`) or `v1.1` build features (`eggnog`, protein clustering, MGnify, GTDB pre-filtering). To run on AWS Batch with a legacy `database.pkl.gz` pathway archive, you **must** check out the frozen **`v1.0.0`** tag (`git checkout v1.0.0`) and build/use matching frozen `v1.0.0` Docker images. Do **not** build `docker/Dockerfile.tethys` + `docker/Dockerfile.awsbatch` from `main` / `v1.1` and pair those images with a legacy `database.pkl.gz` (the `v1.1` runtime image installs `kegg-pathways-completeness` and rejects legacy pathway pickles).

### Current AWS Batch limits (`v1.0.0` frozen contract)
- **Supported modes:** `--mode all`, `build`, `profile`, and `merge` using two `linux/amd64` Docker images (`build` and `tethys`).
- **CheckM2 must be skipped:** Every AWS Batch run currently requires `--skip_checkm2 true` (the pipeline stops before submitting cloud jobs if it is omitted).
- **No `-stub-run` on AWS:** Nextflow dry runs (`-stub` / `-stub-run`) are blocked upfront so processes without stub sections cannot accidentally launch real cloud jobs.
- **Why `us-west-2`?** `conf/awsbatch.config` defaults to **`us-west-2` (AWS's Oregon data center region)**. Keeping your S3 bucket, Docker images, and AWS Batch servers in the same region avoids cross-region data-transfer charges.
- **How costs stay low:** Workers use discounted AWS Spot servers (`m6i.2xlarge` or `m6a.2xlarge` — 8 CPUs, 32 GiB RAM, 200 GiB disk) that scale down to **0 servers when idle**, with no always-on networking hardware billed between runs.

### What you need installed & ready
- **On your local computer (Mac or Linux):** Java 21, Nextflow `26.04.4`, Bash, AWS CLI v2, Docker (with Buildx), `jq`, and `perl` (pre-installed on macOS). Nextflow runs on your local machine and submits each pipeline step to AWS Batch.
- **In your AWS account:**
  - **Paid account plan:** AWS's Free account plan blocks `m6i.2xlarge` and `m6a.2xlarge` servers even when you have promotional credits. Upgrading to a Paid account plan keeps your credits active while removing that block.
  - **Spot CPU limit (`>= 8` CPUs, `16+` recommended):** Check your `us-west-2` limit with:
    ```bash
    aws service-quotas get-service-quota --region us-west-2 --service-code ec2 \
      --quota-code L-34B43A08 --query 'Quota.Value'
    ```
    If it prints `5.0`, request an increase to `16` (free; often auto-approved within minutes):
    ```bash
    aws service-quotas request-service-quota-increase --region us-west-2 \
      --service-code ec2 --quota-code L-34B43A08 --desired-value 16
    ```
  - **Budget alerts (recommended):** In **AWS Billing → Budgets**, create a monthly Fixed Cost Budget with Actual email alerts. If you are using AWS credits, filter **Charge type excludes `Credit`** so alerts track gross spend before your credits run out.
  - **AWS command-line profile (`AWS_PROFILE`):** Create an IAM user access key (*AWS Console → IAM → Users → your user → Security credentials → Create access key → CLI*) and save it locally with `aws configure --profile tethys-batch` (region `us-west-2`; never commit keys to Git). Avoid short-lived `aws login` sessions for full Nextflow runs, since their 15-minute token refreshes can hit rate limits (`429`) during multi-threaded Nextflow polling.

---

## Step 1 — One-Time AWS Setup

The file `infra/awsbatch/stack.yaml` is an AWS CloudFormation template that creates everything `tethys-nf` needs in one command: a private S3 storage bucket, two private Docker image repositories (AWS ECR), an auto-scaling AWS Batch compute queue, and locked-down permissions.

### Look up your account's Default VPC network IDs
A **VPC** (Virtual Private Cloud) is your AWS account's built-in virtual network in `us-west-2`. Every AWS account already comes with a **Default VPC**, **subnets** (network zones inside Oregon), and a **route table** (network routing rules). Run these commands to read those IDs automatically—no manual console hunting needed:

```bash
export AWS_PROFILE=tethys-batch
export AWS_DEFAULT_REGION=us-west-2 AWS_PAGER=""

ACCOUNT_ID=$(aws sts get-caller-identity --query Account --output text)

# Default VPC in us-west-2
VPC_ID=$(aws ec2 describe-vpcs --filters Name=isDefault,Values=true \
  --query 'Vpcs[0].VpcId' --output text)

# Pick two default public subnets (comma-separated)
PUBLIC_SUBNET_IDS=$(aws ec2 describe-subnets --filters Name=vpc-id,Values="$VPC_ID" \
  --query 'Subnets[0:2].SubnetId' --output text | tr '\t' ',')

# Main route table for the Default VPC
WORKER_ROUTE_TABLE_IDS=$(aws ec2 describe-route-tables \
  --filters Name=vpc-id,Values="$VPC_ID" Name=association.main,Values=true \
  --query 'RouteTables[0].RouteTableId' --output text)

# Reuse an existing free S3 network shortcut if your Default VPC already has one (blank otherwise)
S3_ENDPOINT_ID=$(aws ec2 describe-vpc-endpoints \
  --filters Name=vpc-id,Values="$VPC_ID" Name=service-name,Values=com.amazonaws.us-west-2.s3 \
  --query 'VpcEndpoints[0].VpcEndpointId' --output text 2>/dev/null || true)
[ "$S3_ENDPOINT_ID" = "None" ] && S3_ENDPOINT_ID=""

echo "VPC=$VPC_ID  SUBNETS=$PUBLIC_SUBNET_IDS  RTB=$WORKER_ROUTE_TABLE_IDS  S3_EP=${S3_ENDPOINT_ID:-<new>}"
```

### Create the AWS resources
Set `CHECKOUT` to your local `tethys-nf` folder and `LAUNCH` to a separate working folder **outside** the Git repository (with no `conf/local.config` inside it):

```bash
CHECKOUT="/absolute/path/to/tethys-nf"
LAUNCH="$HOME/tethys-aws-run"
STACK="tethys-batch"
RUN_ID="run-01"
BUCKET_NAME="<globally-unique-lowercase-bucket-name>"

aws cloudformation deploy --region us-west-2 \
  --template-file "$CHECKOUT/infra/awsbatch/stack.yaml" \
  --stack-name "$STACK" \
  --capabilities CAPABILITY_IAM \
  --parameter-overrides \
    "BucketName=$BUCKET_NAME" \
    "ValidationId=$RUN_ID" \
    "RepositoryPrefix=${ECR_PREFIX:-tethys-batch}" \
    "VpcId=$VPC_ID" \
    "PublicSubnetIds=$PUBLIC_SUBNET_IDS" \
    "WorkerRouteTableIds=$WORKER_ROUTE_TABLE_IDS" \
    "ExistingS3EndpointId=${S3_ENDPOINT_ID}" \
    "RootVolumeGiB=${ROOT_VOLUME_GIB:-200}" \
    "WorkRetentionDays=${WORK_RETENTION_DAYS:-30}"

# Helper to read names/IDs created by the template
stack_outputs=$(aws cloudformation describe-stacks --region us-west-2 --stack-name "$STACK" \
  --query 'Stacks[0].Outputs' --output json)
stack_output() {
  jq -er --arg key "$1" '.[] | select(.OutputKey == $key) | .OutputValue' <<< "$stack_outputs"
}
BUCKET=$(stack_output DataBucketName)
```

> **Disk space tip:** Nextflow's `disk` directive is ignored on EC2 AWS Batch—the disk size comes from `ROOT_VOLUME_GIB` above (`200` GiB by default). For very large FASTQ files (which expand into large uncompressed `mapped.sam` temporary files), raise `ROOT_VOLUME_GIB` before deploying so workers keep at least 25% free space.

---

## Step 2 — Build and Upload the Two Pipeline Containers

> Ensure `$CHECKOUT` is checked out at tag `v1.0.0` before building these images so the installed `tethys` image and `/opt/tethys` scripts match the frozen `v1.0.0` `database.pkl.gz` AWS Batch contract. Also note that `docker/Dockerfile.tethys` installs `kegg-pathways-completeness` on `v1.1` (which bundles KEGG-derived files) and `LICENSE`/`NOTICE` are copied into `/opt/tethys/`; keep ECR repositories private.

AWS Batch servers run on `x86_64` (`linux/amd64`) CPUs. Build the two base Docker images for `linux/amd64`, add the thin AWS layer (`docker/Dockerfile.awsbatch`, which adds AWS CLI v2, `ps`, and `/opt/tethys` scripts without changing scientific packages), upload them to AWS container storage (ECR), and save their exact `@sha256` version IDs:

```bash
# Build the two scientific base images for x86_64
docker buildx build --platform linux/amd64 --load -f "$CHECKOUT/docker/Dockerfile.build"  -t tethys-nf-build:amd64  "$CHECKOUT"
docker buildx build --platform linux/amd64 --load -f "$CHECKOUT/docker/Dockerfile.tethys" -t tethys-nf-tethys:amd64 "$CHECKOUT"

export IMAGE_TAG="$RUN_ID"
mkdir -p "$LAUNCH/image-evidence"
build_uri=$(stack_output BuildRepositoryUri)
tethys_uri=$(stack_output TethysRepositoryUri)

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
  docker push "$uri:$IMAGE_TAG" >&2
  digest=$(aws ecr describe-images --region us-west-2 --repository-name "${uri#*/}" \
    --image-ids "imageTag=$IMAGE_TAG" --query 'imageDetails[0].imageDigest' --output text)
  [[ $digest =~ ^sha256:[a-f0-9]{64}$ ]]
  docker buildx imagetools inspect --format '{{json .Image}}' "$uri@$digest" > "$evidence.platform.json"
  jq -e '.os == "linux" and .architecture == "amd64"' "$evidence.platform.json" >/dev/null
  printf '%s\n' "$uri@$digest" | tee "$evidence.image"
)

push_image tethys-nf-build:amd64  "$build_uri"  build &&
  push_image tethys-nf-tethys:amd64 "$tethys_uri" tethys
```

---

## Step 3 — Upload Your Data and Databases to S3

Organize files inside `s3://$BUCKET` into separate folders (only `work/` auto-deletes after 30 days; inputs, references, and results stay until you remove them):

```text
s3://<bucket>/
├── inputs/<cohort>/
│   ├── genomes/                 # uncompressed *.fna / *.fa / *.fasta assemblies
│   ├── reads/                   # paired *.fastq.gz files
│   └── samplesheet.csv          # relative reads/... paths or full s3:// URIs
├── references/
│   ├── kofam/<release>/
│   │   ├── profiles.tar.gz      # single archived KOfam profiles tarball
│   │   └── ko_list              # uncompressed ko_list
│   └── pathway/<release>/
│       └── database.pkl.gz      # frozen kegg_pathway_profiler database
├── work/<run-id>/               # Nextflow temporary work files (needed for -resume)
└── results/<run-id>/            # final published pipeline outputs
```

For `build` or `all` runs, export the SHA-256 checksums of your uploaded reference files (check locally with `shasum -a 256 <file>`) so the pipeline verifies them before running:

```bash
export TETHYS_KOFAM_PROFILES_SHA256="<sha256-of-profiles.tar.gz>"
export TETHYS_KOFAM_KO_LIST_SHA256="<sha256-of-ko_list>"
export TETHYS_PATHWAY_DB_SHA256="<sha256-of-database.pkl.gz>"
```

---

## Step 4 — Launch or Resume the Pipeline

Run Nextflow from your separate `$LAUNCH` folder (never from inside the repo if `conf/local.config` exists). On macOS, `caffeinate -i` stops your computer from sleeping while it waits on AWS Batch jobs:

```bash
cd "$LAUNCH"
export NXF_VER=26.04.4
export NXF_HOME="$LAUNCH/nextflow-home"
export TETHYS_AWS_QUEUE="$(stack_output JobQueueArn)"
export TETHYS_AWS_JOB_ROLE="$(stack_output JobRoleArn)"
export TETHYS_AWS_BUILD_IMAGE="$(cat "$LAUNCH/image-evidence/build.image")"
export TETHYS_AWS_TETHYS_IMAGE="$(cat "$LAUNCH/image-evidence/tethys.image")"

printf "aws.batch.logsGroup = '%s'\n" "$(stack_output BatchLogGroupName)" > batch-ops.config

# Make sure the Batch queue is enabled before launching
aws batch update-job-queue --region us-west-2 --job-queue "$TETHYS_AWS_QUEUE" --state ENABLED

WORK="s3://$BUCKET/work/$RUN_ID"
OUT="s3://$BUCKET/results/$RUN_ID"
INPUT="s3://$BUCKET/inputs/<cohort>"
KOFAM_S3_PREFIX="s3://$BUCKET/references/kofam/<release>"
PATHWAY_S3_OBJECT="s3://$BUCKET/references/pathway/<release>/database.pkl.gz"

run_batch() {
  caffeinate -i nextflow -c batch-ops.config run "$CHECKOUT" -profile awsbatch \
    -w "$WORK" --outdir "$OUT" --skip_checkm2 true "$@"
}

# Full run (build + profile + merge)
run_batch --mode all \
  --genomes_dir "$INPUT/genomes" \
  --samplesheet "$INPUT/samplesheet.csv" \
  --kofam_db "$KOFAM_S3_PREFIX" \
  --pathway_db "$PATHWAY_S3_OBJECT" \
  -with-trace all.trace.tsv
```

### Other modes and resuming

```bash
# Profile new samples against a prebuilt index already on S3
INDEX_S3="s3://$BUCKET/results/<build-run-id>/build/tethys/index"
run_batch --mode profile --samplesheet "$INPUT/samplesheet.csv" --index_dir "$INDEX_S3" -with-trace profile.trace.tsv

# Re-merge published profile tables into NetCDF files (always runs fresh even with -resume)
run_batch --mode merge --index_dir "$INDEX_S3" -with-trace merge.trace.tsv

# Resume a previous run (run from the same $LAUNCH folder with the same work folder & image IDs)
nextflow log
run_batch --mode all \
  --genomes_dir "$INPUT/genomes" \
  --samplesheet "$INPUT/samplesheet.csv" \
  --kofam_db "$KOFAM_S3_PREFIX" \
  --pathway_db "$PATHWAY_S3_OBJECT" \
  -resume "$SESSION_ID" \
  -with-trace all-resume.trace.tsv
```

---

## Step 5 — Monitor, Shut Down, and Clean Up

### Watching a live run
- Open **AWS Batch → Jobs** in the AWS Console (top-right region set to **Oregon `us-west-2`**), pick your job queue from the dropdown, and check `Runnable` / `Running` / `Succeeded`.
- If a job stays stuck waiting (`RUNNABLE`) for more than **20 minutes**, check its **Status reason** in the console; if still stuck at **30 minutes**, run the shutdown script below.

### Shut down cleanly after every run
Once Nextflow finishes (or if you stop it early with `Ctrl+C`), run the shutdown script. It disables the queue, stops any remaining jobs, and confirms twice (60 seconds apart) that **0 cloud servers, 0 worker disks, and 0 worker IP addresses** remain active:

```bash
set -o pipefail
"$CHECKOUT/infra/awsbatch/emergency-shutdown.sh" "$ACCOUNT_ID" "$STACK" 1800 \
  2>&1 | tee "$LAUNCH/shutdown-$(date -u +%Y%m%dT%H%M%SZ).log"
```

### Keeping it parked vs. deleting everything
- **Keep parked between runs (~$0.13/month):** Download your `results/`, delete temporary `work/` and `results/` folders from S3, and leave the queue disabled at 0 servers. Keeping the setup, two Docker images (~$0.09/mo), and S3 reference databases (~$0.04/mo) lets you start your next dataset right at Step 4.
- **Delete everything ($0.00/month):**
  1. Empty and delete `s3://$BUCKET` (CloudFormation keeps the bucket by default so data is not lost accidentally).
  2. Delete the images inside both ECR container repositories.
  3. Delete the CloudFormation stack:
     ```bash
     aws cloudformation delete-stack --region us-west-2 --stack-name "$STACK"
     aws cloudformation wait stack-delete-complete --region us-west-2 --stack-name "$STACK"
     ```
  4. Delete your temporary `tethys-batch` IAM access key under **IAM → Users → Security credentials**.
