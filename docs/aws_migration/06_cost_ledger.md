# AWS validation cost ledger

## 11 December 2026 · Stage 5B paused before compute

The owner authorized **$2.00** for Stage 5B in `us-west-2`. Stage 5A and the local comparisons incurred $0 in AWS charges. The [deployment checkpoint](05_validation_report.md#stage-5b-deployment-checkpoint) covers the stack and two private image pushes. Estimates are in USD before credits, excluding tax. No billing statement has been reconciled.

| Item | Measured usage through pause | Estimated cost |
| --- | --- | ---: |
| Spot EC2 | 0 jobs, 0 instance-minutes | $0 |
| Worker gp3 and public IPv4 | 0 volume-minutes and 0 address-minutes | $0 |
| S3 and CloudWatch | Empty canary prefix, no probe logs or data transfers. Only setup and inspection requests | < $0.01 |
| Private ECR | 331,023,752 bytes for build and 542,778,330 bytes for Tethys. Both retained | < $0.01 through pause |

**Estimated total through pause under $0.01.** Both images together represent 0.874 decimal GB before any sharing. At [ECR private storage rates](https://aws.amazon.com/ecr/pricing/) of $0.10/GB-month, allow **$0.088 per month** while retained, or about $0.003/day. Uploads incur no inbound transfer fee. Recalculate elapsed storage before resuming. An idle queue still leaves this storage charge.

### Compute estimate for the authorization check

The preflight Spot price snapshot across four AZs ranged from $0.1130 to $0.1705 per instance-hour for the two allowed types. Budgeting [gp3](https://aws.amazon.com/ebs/pricing/) at $0.08/GB-month over 720 hours and [public IPv4](https://aws.amazon.com/vpc/pricing/) at $0.005/hour gives $0.198 per worker-hour at the observed high rate. Allowing for one extra worker, two workers for one hour including drain would cost about $0.40. This is a projection. No compute was purchased.

Refresh Spot prices and allow for storage, [S3 requests](https://aws.amazon.com/s3/pricing/), [logs](https://aws.amazon.com/cloudwatch/pricing/) and drain time before submitting. Keep the CE maximum at 8 vCPUs. Inspect stalled RUNNABLE jobs at 20 minutes and begin shutdown at 30 minutes unresolved, or sooner if projected spend threatens the ceiling.

## 11 December 2026 · Early drain after the two transport submissions

The [transport attempt](05_validation_report.md#stage-5b-transport-attempt) reused the deployed stack and both stored images. The price check still ranged from $0.1130 to $0.1705 per instance-hour. Auto Scaling rejected the worker launches under the account plan. Both jobs were cancelled before execution.

| Probe | Batch job ID | Execution attempts | Instance-minutes |
| --- | --- | ---: | ---: |
| build | `3b8e2247-2ffc-400f-8b3d-5ade3d2692df` | 0 | 0 |
| tethys | `ce739581-ba6e-42a8-b983-dd828104ae8c` | 0 | 0 |

The request for 8 desired vCPUs resulted in zero EC2, gp3 and public IPv4 minutes. No job logs or canary objects were produced. Estimated worker cost was **$0.00**. Cumulative Stage 5B spend through this drain is estimated at **under $0.01 of $2.00** including the retained images and S3 inspection requests. The ECR storage estimate above continues while the images remain stored. The two checkpoints are cumulative and should not be added together.

## 12 December 2026 · Paid-plan attempt

The [Paid-plan attempt](05_validation_report.md#stage-5b-paid-plan-attempt) refreshed Linux Spot prices for the two permitted instance types. The observed range was **$0.1140–$0.1708 per instance-hour**. At the high rate, 200 GiB of gp3 and one public IPv4 bring the estimate to **$0.198 per worker-hour**. Allowing two workers for one hour, including drain, plus a $0.15 reserve for storage, requests and logs gave a pre-submit estimate of **$0.55** against the **$2.00** ceiling. [EC2 Spot pricing](https://aws.amazon.com/ec2/spot/pricing/) · [EBS pricing](https://aws.amazon.com/ebs/pricing/) · [VPC pricing](https://aws.amazon.com/vpc/pricing/)

| Probe | Batch job ID | Execution attempts | Instance-minutes |
| --- | --- | ---: | ---: |
| build | `7d5b8b3f-f514-4592-b1f3-cbbd78bce308` | 0 | 0 |
| tethys | `c1c6b427-5ed6-4872-be0a-84e6bcfec8a9` | 0 | 0 |

Both jobs were cancelled before startup. Measured worker usage was **0 instance-minutes, 0 gp3 volume-minutes and 0 public IPv4 address-minutes**, at an estimated **$0.00**. No probe logs or canary objects were produced. Approximately one more day of retained ECR storage added about $0.003. Including S3 inspection requests, cumulative Stage 5B spend is estimated at **under $0.02 of $2.00** before credits. Charges have not been reconciled to a billing statement. [ECR pricing](https://aws.amazon.com/ecr/pricing/) · [S3 pricing](https://aws.amazon.com/s3/pricing/)

## 12 December 2026 · Sequential polling rerun

The [rerun](05_validation_report.md#stage-5b-sequential-polling-rerun) refreshed Spot prices at **$0.1140–$0.1708 per instance-hour** for the two allowed types. The pre-submit allowance was **$0.55** for two workers for one hour, including drain, 200 GiB gp3 roots, public IPv4 and a $0.15 reserve for storage, requests and logs. The prior cumulative estimate was under $0.02. [EC2 Spot pricing](https://aws.amazon.com/ec2/spot/pricing/) · [EBS pricing](https://aws.amazon.com/ebs/pricing/) · [VPC pricing](https://aws.amazon.com/vpc/pricing/)

| Probe | Batch job ID | Execution attempts | Container elapsed |
| --- | --- | ---: | ---: |
| build | `b00d2052-2302-4744-827e-91b189992ff0` | 1 | 28.044 s |
| tethys | `7e166f5f-20d1-4b8d-89db-90bd67932364` | 1 | 27.938 s |
| Deliberate failure | `c85a1c5d-4a09-4fa1-ba52-fbc37fbab34f` | 1 | 0.116 s |
| Timeout | `73a91042-967b-482c-8b36-d0245b161fbf` | 1 | 95.535 s |
| Live sleep | `207522fa-dec9-47f2-86df-df58b05042f9` | 1 | 47.367 s |
| Queued canary | `b0f863a8-66b3-43f9-a5f1-a16f83adbfeb` | 0 | 0 s |

One `m6a.2xlarge` in `us-west-2b` served the entire rerun. EC2 recorded launch at 23:46:20 UTC and Auto Scaling recorded successful termination at 23:53:25 UTC, for **7.08 elapsed instance-minutes**. The first qualifying zero-capacity poll started at 23:54:03 UTC, giving a conservative 7.72-minute bound for the worker's root volume and public IPv4 lifetime.

| Item | Usage and rate | Estimated cost |
| --- | --- | ---: |
| EC2 Spot | 7.08 instance-minutes at $0.1694/hour | $0.0200 |
| gp3 root | Up to 7.72 volume-minutes at $0.08/GiB-month, 200 GiB, 3,000 IOPS, 125 MiB/s | $0.0029 |
| Public IPv4 | Up to 7.72 address-minutes at $0.005/hour | $0.0007 |
| S3, CloudWatch and incremental ECR storage | Six canary objects, 264 bytes total, and about 8.3 kB of retrieved logs. Both ECR images remain stored | < $0.001 |

Estimated rerun spend was **under $0.03**, with **under $0.05 cumulative Stage 5B spend of the $2.00 ceiling**. These figures are before credits and have not been reconciled to a billing statement. [S3 pricing](https://aws.amazon.com/s3/pricing/) · [CloudWatch pricing](https://aws.amazon.com/cloudwatch/pricing/) · [ECR pricing](https://aws.amazon.com/ecr/pricing/)

## 13 December 2026 · Stage 5C

**Estimated spend through validation is under $0.13 of the $5.00 ceiling**, before credits and excluding tax. Including a further 30 days of retained storage gives a planning estimate under **$0.27**. These are usage estimates pending billing reconciliation. The [validation report](05_validation_report.md#stage-5c-all-mode-validation) lists all 17 Batch IDs, resource measurements and the failed golden comparison for session `bfa76834-d18a-43e3-87be-bbea12b88312`.

Before queue enablement the regional Linux Spot snapshot ranged from $0.1164 to $0.1708 per instance-hour. The operator budget allowed two workers, a two-hour driver cutoff and 30 minutes for shutdown. At a $0.45/hour compute guard plus gp3 and IPv4, five worker-hours and $1 for other charges gave a **$3.39** allowance. No RUNNABLE inspection or budget stop was triggered. [Spot pricing](https://aws.amazon.com/ec2/spot/pricing/)

| Worker and zone | EC2 launch UTC | Auto Scaling termination UTC | Instance-minutes | Estimated Spot cost |
| --- | --- | --- | ---: | ---: |
| m6a.2xlarge, us-west-2a | 18:41:31 | 19:05:07 | 23.60 | $0.0620 |
| m6i.2xlarge, us-west-2d | 19:06:47 | 19:11:23 | 4.60 | $0.0089 |
| **Total** | | | **28.20** | **$0.0709** |

The m6a rate was $0.1570/hour until 19:00 UTC and $0.1595/hour thereafter. The m6i rate was $0.1164/hour. The two workers ran sequentially. The first zero poll at 19:12:00 gives a conservative combined 35.70 minutes for roots and addresses if both are counted from their respective launch times to that poll. The second poll at 19:13:10 confirmed zero. The queue remains disabled.

| Other charges | Basis | Estimate or allowance |
| --- | --- | ---: |
| [gp3](https://aws.amazon.com/ebs/pricing/) | 200 GiB per root, 3,000 IOPS, 125 MiB/s, $0.08/GiB-month over 720 hours | $0.0133 |
| [Public IPv4](https://aws.amazon.com/vpc/pricing/) | $0.005 per address-hour | $0.0030 |
| [S3](https://aws.amazon.com/s3/pricing/) transfer | 56,917,477 result bytes plus small task controls and CDS checks, allowing for paid outbound transfer | $0.0070 |
| Requests, [CloudWatch](https://aws.amazon.com/cloudwatch/pricing/) and storage to date | Request allowance, 145,953 log message bytes, private S3 data and incremental [ECR](https://aws.amazon.com/ecr/pricing/) storage since Stage 5B | $0.0300 |

Retained S3 data totals 1,950,365,667 bytes across the 12 source objects, work and results. Using decimal GB for a conservative projection, allow $0.045/month at $0.023/GB-month and $0.088/month for the two retained ECR images. Work has a 30-day lifecycle. Other retained data continues to accrue storage charges. No teardown was performed.

Including the previous cumulative estimate under $0.05, validation spend through this checkpoint is estimated under **$0.18 of $50**, leaving over **$49.82** before future retention. The 30-day projection is separate from spend through the checkpoint.

## 13 December 2026 · Stage 5E

**Estimated Stage 5E spend under $0.09. Cumulative validation estimate under $0.27 of $5.00**, including the prior $0.18 allowance. Estimated headroom exceeds $4.73. These are usage estimates in USD before credits and tax, pending billing reconciliation. [Validation results](05_validation_report.md#stage-5e-resume-and-native-repeatability)

The two regional Linux Spot snapshots ranged from $0.1164 to $0.1708 per hour. The preflight guard covered two workers for two hours plus a 30-minute drain at $0.45 per worker-hour, 200 GiB gp3 and one public IPv4 each. Including $1 for other charges and $0.18 prior spend gave a $3.57 ceiling for the planned run. No stall or cost stop fired.

| Worker and zone | EC2 launch UTC | Auto Scaling termination UTC | Seconds | Spot USD/hour | Estimated USD |
| --- | --- | --- | ---: | ---: | ---: |
| m6a.2xlarge, us-west-2b | 20:33:18 | 20:39:50 | 392 | 0.1703 | 0.01854 |
| m6a.2xlarge, us-west-2d | 20:41:22 | 20:48:23 | 421 | 0.1708 | 0.01997 |
| **Total** | | | **813** | | **0.03852** |

The workers served 16 jobs over 13.55 instance-minutes. For storage and addresses, counting both workers from launch through the first qualifying zero poll at 20:49:01 UTC gives a conservative 1,402 seconds combined.

| Other usage | Basis | Estimate or allowance |
| --- | --- | ---: |
| [gp3](https://aws.amazon.com/ebs/pricing/) | 200 GiB per root at $0.08/GiB-month over 720 hours | $0.00866 |
| [Public IPv4](https://aws.amazon.com/vpc/pricing/) | $0.005 per address-hour | $0.00195 |
| [S3 transfer](https://aws.amazon.com/s3/pricing/) | 21,169,105 downloaded result bytes plus control files | $0.004 |
| Requests, logs and incremental storage | S3 operations, 99,098 retrieved log message bytes, [CloudWatch](https://aws.amazon.com/cloudwatch/pricing/) and retained data during validation | $0.030 |

**Parked monthly allowance is approximately $0.13.** Three [S3](https://aws.amazon.com/s3/pricing/) reference objects total 1,573,022,074 bytes at $0.023/decimal GB-month, about $0.0362. Two private [ECR](https://aws.amazon.com/ecr/pricing/) images total 873,802,082 bytes at $0.10/decimal GB-month, about $0.0874. Budget $0.13 for the combined $0.1236 monthly storage estimate, separate from spend to date. The retained stack has a disabled queue, zero desired vCPUs and no worker resources.
