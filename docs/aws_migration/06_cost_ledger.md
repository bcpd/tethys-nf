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
