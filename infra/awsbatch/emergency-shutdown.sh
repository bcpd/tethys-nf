#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage: emergency-shutdown.sh ACCOUNT_ID STACK_NAME [TIMEOUT_SECONDS]

Stop the Nextflow driver first. Use the shutdown AWS profile or credentials.
Drains only the named Tethys stack in us-west-2. The timeout defaults to
1800 seconds (minimum 120). Save stdout and stderr as shutdown evidence.
USAGE
}

fail() {
  printf 'Shutdown incomplete: %s\n' "$*" >&2
  exit 1
}

if [[ ${1:-} == --help ]]; then
  usage
  exit 0
fi
if [[ $# -lt 2 || $# -gt 3 ]]; then
  usage >&2
  exit 2
fi

account=$1
stack_name=$2
timeout_seconds=${3:-1800}
region=us-west-2
if [[ ! $account =~ ^[0-9]{12}$ || ! $stack_name =~ ^[A-Za-z][A-Za-z0-9-]{0,127}$ ||
      ! $timeout_seconds =~ ^[1-9][0-9]{2,5}$ ]] || (( timeout_seconds < 120 )); then
  usage >&2
  exit 2
fi
for tool in aws jq perl; do
  command -v "$tool" >/dev/null || fail "$tool is required"
done

export AWS_PAGER='' AWS_CLI_AUTO_PROMPT=off AWS_IGNORE_CONFIGURED_ENDPOINT_URLS=true AWS_MAX_ATTEMPTS=2
deadline=$((SECONDS + timeout_seconds))

aws_call() {
  local remaining=$((deadline - SECONDS))
  if (( remaining <= 0 )); then
    printf 'Shutdown deadline reached before aws %s %s\n' "$1" "$2" >&2
    return 1
  fi
  # The alarm covers the whole CLI invocation, including paginated results.
  perl -e 'alarm shift; exec @ARGV or die "exec aws: $!\n"' -- "$remaining" \
    aws --region "$region" --output json --cli-connect-timeout 5 --cli-read-timeout 10 "$@"
}

stack_output() {
  jq -er --arg key "$1" '.Outputs[] | select(.OutputKey == $key) | .OutputValue' <<< "$stack"
}

identity=$(aws_call sts get-caller-identity) || fail 'unable to check AWS identity'
[[ $(jq -er '.Account' <<< "$identity") == "$account" ]] || fail "credentials are outside account $account"
stack=$(aws_call cloudformation describe-stacks --stack-name "$stack_name" |
  jq -ce --arg name "$stack_name" '.Stacks | select(length == 1) | .[0] | select(.StackName == $name)') ||
  fail "unable to resolve stack $stack_name"
stack_id=$(jq -er '.StackId' <<< "$stack")
queue=$(stack_output JobQueueArn) || fail 'missing JobQueueArn'
ce=$(stack_output ComputeEnvironmentArn) || fail 'missing ComputeEnvironmentArn'
worker_group=$(stack_output WorkerSecurityGroupId) || fail 'missing WorkerSecurityGroupId'
if [[ $stack_id != "arn:aws:cloudformation:$region:$account:stack/$stack_name/"* ||
      $queue != "arn:aws:batch:$region:$account:job-queue/"* ||
      $ce != "arn:aws:batch:$region:$account:compute-environment/"* ||
      ! $worker_group =~ ^sg-[0-9a-f]+$ ]]; then
  fail 'stack outputs do not match the requested account and region'
fi
jq -cn --argjson identity "$identity" --arg region "$region" --arg stack "$stack_id" \
  --arg queue "$queue" --arg ce "$ce" --arg group "$worker_group" \
  '{identity: $identity, region: $region, stack: $stack, queue: $queue, computeEnvironment: $ce, workerSecurityGroup: $group}'

scoped_queue() {
  aws_call batch describe-job-queues --job-queues "$queue" |
    jq -ce --arg queue "$queue" --arg ce "$ce" '
      .jobQueues | select(length == 1) | .[0] |
      select(.jobQueueArn == $queue and [.computeEnvironmentOrder[].computeEnvironment] == [$ce])'
}

queue_info=$(scoped_queue) || fail 'the stack queue does not point exclusively to the stack compute environment'
if [[ $(jq -er '.state' <<< "$queue_info") != DISABLED ]]; then
  aws_call batch update-job-queue --job-queue "$queue" --state DISABLED ||
    fail "could not disable $queue"
fi

states=(SUBMITTED PENDING RUNNABLE STARTING RUNNING)
reason="Tethys shutdown for CloudFormation stack $stack_name"
unconfirmed='[]'
observed_instances='[]'
observed_volumes='[]'
zero_polls=0

poll_jobs() {
  local state action ids job batch_ids snapshot reported outstanding count remaining offset
  active_jobs=0
  for state in "${states[@]}"; do
    # AWS CLI auto-paginates JSON results. A failed page aborts the entire read.
    ids=$(aws_call batch list-jobs --job-queue "$queue" --job-status "$state" |
      jq -ce '.jobSummaryList | select(type == "array") | map(.jobId) |
        select(all(.[]; type == "string" and length > 0))') ||
      fail "unable to list $state jobs"
    count=$(jq 'length' <<< "$ids")
    active_jobs=$((active_jobs + count))
    unconfirmed=$(jq -c --argjson ids "$ids" '. + $ids | unique' <<< "$unconfirmed")
    case "$state" in
      STARTING|RUNNING) action=terminate-job ;;
      *) action=cancel-job ;;
    esac
    while IFS= read -r job; do
      printf '%s %s (%s)\n' "$action" "$job" "$state"
      if ! aws_call batch "$action" --job-id "$job" --reason "$reason"; then
        printf 'Request failed for %s. Will recheck its state.\n' "$job" >&2
      fi
    done < <(jq -r '.[]' <<< "$ids")
  done

  # DescribeJobs accepts at most 100 IDs. Keep missing/nonterminal IDs for the next poll.
  outstanding=$unconfirmed
  unconfirmed='[]'
  remaining=$(jq 'length' <<< "$outstanding")
  for ((offset = 0; offset < remaining; offset += 100)); do
    batch_ids=$(jq -c --argjson offset "$offset" '.[$offset:$offset + 100]' <<< "$outstanding")
    local -a jobs
    IFS=' ' read -r -a jobs <<< "$(jq -r 'join(" ")' <<< "$batch_ids")"
    snapshot=$(aws_call batch describe-jobs --jobs "${jobs[@]}" |
      jq -ce --arg queue "$queue" --argjson ids "$batch_ids" '
        .jobs | select(type == "array") |
        select(all(.[]; . as $job | .jobQueue == $queue and ($ids | index($job.jobId)) != null)) |
        map({jobId, jobName, status, statusReason, stoppedAt,
             containerReason: .container.reason, exitCode: .container.exitCode})') ||
      fail 'unable to describe the observed jobs in the stack queue'
    jq -c '.[]' <<< "$snapshot"
    reported=$(jq -c '[.[] | select(.status == "SUCCEEDED" or .status == "FAILED") | .jobId]' <<< "$snapshot")
    unconfirmed=$(jq -c --argjson ids "$batch_ids" --argjson terminal "$reported" '. + ($ids - $terminal)' <<< "$unconfirmed")
  done
}

poll_workers() {
  local capacity cluster status listed workers ids volumes interfaces offset
  capacity=$(aws_call batch describe-compute-environments --compute-environments "$ce" |
    jq -ce --arg ce "$ce" '
      .computeEnvironments | select(length == 1) | .[0] |
      select(.computeEnvironmentArn == $ce and .type == "MANAGED" and .computeResources.type == "SPOT") |
      select(.ecsClusterArn and (.computeResources.desiredvCpus | type == "number")) |
      {ecsClusterArn, state, status, statusReason, minvCpus: .computeResources.minvCpus,
       desiredvCpus: .computeResources.desiredvCpus}') || fail 'unable to verify the compute environment'
  printf '%s\n' "$capacity"
  cluster=$(jq -er '.ecsClusterArn' <<< "$capacity")
  [[ $cluster == "arn:aws:ecs:$region:$account:cluster/"* ]] || fail 'compute environment returned an unexpected ECS cluster'
  zero_workers=true
  if ! jq -e '.state == "ENABLED" and .status == "VALID" and .minvCpus == 0 and .desiredvCpus == 0' <<< "$capacity" >/dev/null; then
    zero_workers=false
  fi
  for status in ACTIVE DRAINING; do
    listed=$(aws_call ecs list-container-instances --cluster "$cluster" --status "$status" |
      jq -ce '.containerInstanceArns | select(type == "array")') || fail "unable to list $status container instances"
    jq -cn --arg status "$status" --argjson instances "$listed" '{ecsState: $status, containerInstances: $instances}'
    [[ $listed == '[]' ]] || zero_workers=false
  done

  # The dedicated security group finds workers that have not registered with ECS yet.
  workers=$(aws_call ec2 describe-instances --filters "Name=instance.group-id,Values=$worker_group" \
    'Name=instance-state-name,Values=pending,running,shutting-down,stopping,stopped' |
    jq -ce '.Reservations | select(type == "array") | [.[].Instances[] |
      {instanceId: .InstanceId, state: .State.Name, publicIPv4: .PublicIpAddress, rootDevice: .RootDeviceName,
       volumes: [.BlockDeviceMappings[]? | {device: .DeviceName, id: .Ebs.VolumeId, deleteOnTermination: .Ebs.DeleteOnTermination}]}]') ||
    fail 'unable to verify EC2 workers'
  jq -cn --argjson workers "$workers" '{ec2Workers: $workers}'
  [[ $workers == '[]' ]] || zero_workers=false
  observed_instances=$(jq -c --argjson workers "$workers" '. + [$workers[].instanceId] | unique' <<< "$observed_instances")
  if [[ $observed_instances != '[]' ]]; then
    local -a instance_ids
    IFS=' ' read -r -a instance_ids <<< "$(jq -r 'join(" ")' <<< "$observed_instances")"
    for ((offset = 0; offset < ${#instance_ids[@]}; offset += 50)); do
      listed=$(aws_call autoscaling describe-auto-scaling-instances --instance-ids "${instance_ids[@]:offset:50}" |
        jq -ce '.AutoScalingInstances | select(type == "array")') ||
        fail 'unable to verify Auto Scaling membership'
      jq -cn --argjson workers "$listed" '{autoScalingWorkers: $workers}'
      [[ $listed == '[]' ]] || zero_workers=false
    done
  fi

  observed_volumes=$(jq -c --argjson workers "$workers" '. + [$workers[].volumes[].id | strings] | unique' <<< "$observed_volumes")
  volumes=$(aws_call ec2 describe-volumes --filters "Name=tag:TethysBatchStack,Values=$stack_id" |
    jq -ce '.Volumes | select(type == "array") | map({id: .VolumeId, state: .State, attachments: .Attachments})') ||
    fail 'unable to check tagged worker volumes'
  if [[ $observed_volumes != '[]' ]]; then
    ids=$(jq -r 'join(",")' <<< "$observed_volumes")
    listed=$(aws_call ec2 describe-volumes --filters "Name=volume-id,Values=$ids" |
      jq -ce '.Volumes | select(type == "array") | map({id: .VolumeId, state: .State, attachments: .Attachments})') ||
      fail 'unable to check observed worker volumes'
    volumes=$(jq -c --argjson listed "$listed" '. + $listed | unique_by(.id)' <<< "$volumes")
  fi
  jq -cn --argjson volumes "$volumes" '{workerVolumes: $volumes}'
  [[ $volumes == '[]' ]] || zero_workers=false

  interfaces=$(aws_call ec2 describe-network-interfaces --filters "Name=group-id,Values=$worker_group" |
    jq -ce '.NetworkInterfaces | select(type == "array") | map({id: .NetworkInterfaceId, status: .Status,
      publicIPv4: ([.Association.PublicIp, .PrivateIpAddresses[]?.Association.PublicIp] | map(strings) | unique)})') ||
    fail 'unable to verify worker network interfaces and public IPv4 addresses'
  jq -cn --argjson interfaces "$interfaces" '{workerInterfaces: $interfaces}'
  [[ $interfaces == '[]' ]] || zero_workers=false
}

while (( SECONDS < deadline )); do
  printf 'Poll at %s\n' "$(date -u '+%Y-%m-%dT%H:%M:%SZ')"
  queue_info=$(scoped_queue) || fail 'unable to verify the queue and compute environment association'
  queue_state=$(jq -er '.state' <<< "$queue_info")
  if [[ $queue_state != DISABLED ]]; then
    aws_call batch update-job-queue --job-queue "$queue" --state DISABLED ||
      fail "could not disable $queue"
  fi
  poll_jobs
  poll_workers
  if [[ $queue_state == DISABLED && $active_jobs == 0 && $unconfirmed == '[]' && $zero_workers == true ]]; then
    zero_polls=$((zero_polls + 1))
    if (( zero_polls == 2 )); then
      printf 'Verified two zero-capacity polls 60 seconds apart. Queue remains disabled.\n'
      exit 0
    fi
  else
    zero_polls=0
  fi
  if (( deadline - SECONDS <= 60 )); then
    break
  fi
  sleep 60
done

fail "timed out draining $queue; check the recorded jobs and capacity before retrying"
