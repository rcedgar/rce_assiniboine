# Finishing step 2 on EC2 — rnalab account (797308887321)

**Situation.** ~12 h of watson left; step 2 needs ~40 h more. As of 2026-10-03
22:33 UTC: 32.7% of compute done, **18,343 watson-thread-hours remaining**
(one of watson's 480 hyperthreads for an hour).

**Verdict: run the whole remainder on EC2. ~$288 spot, 6-8 h, watson deadline
becomes irrelevant.**

## Why rnalab, not igem

| | igem (217113048582) | **rnalab (797308887321)** |
|---|---|---|
| On-Demand Standard | 128 vCPU (16 in use) | **41,169 vCPU** |
| Spot Standard | 32 vCPU | **112,398 vCPU** |
| usable today | **144 vCPU -> 4.4 days** | **no practical ceiling** |
| credentials | SSO, expires | IAM user `rnalab-dennis`, no expiry |

igem needed a quota increase with hours-to-days lead time and a real chance of
refusal (its granted history tops out at 128-200 vCPU). rnalab needs nothing.
Verified in rnalab: `RunInstances` dry-run succeeds, IAM role creation works,
default VPC has subnets in all 6 AZs, multipart upload to `petadex-tmp` runs at
**73 MB/s** (so the 81 GB of remaining chunks stage in ~18 min).

## Scope and cost

Spot, us-east-1, priced per unit of actual work (per-thread performance
discounted against watson's Xeon 6978P / Granite Rapids):

| instance | vCPU | thread-equiv | $/thread-h | whole job | tail only |
|---|---|---|---|---|---|
| **c6i.32xlarge** | 128 | 96 | **0.0157** | **$288** | $204 |
| c7i.48xlarge | 192 | 163 | 0.0196 | $360 | $254 |
| m7i.48xlarge | 192 | 163 | 0.0215 | $394 | $278 |
| c7a.48xlarge | 192 | 173 | 0.0242 | $443 | $313 |

c6i.32xlarge is cheapest per unit work despite being the oldest silicon.
Total compute is fixed, so **fleet size buys wall time at no extra cost**:

| instances | vCPU | wall time | cost |
|---|---|---|---|
| 8 | 1,024 | 23.9 h | $288 |
| 16 | 2,048 | 11.9 h | $288 |
| **24** | 3,072 | **8.0 h** | $288 |
| 32 | 4,096 | 6.0 h | $288 |
| 48 | 6,144 | 4.0 h | $288 |

Plus ~$6 if the ~70 GB of results are pulled back out of S3; storage negligible.

**Doing the whole remainder costs only ~$84 more than the >2000 nt tail alone**
($288 vs $204) and buys a great deal: no 2000-nt split, no two result sets to
merge, no dependence on watson finishing anything, and one uniform pass.
That is the recommendation — the earlier split-at-2000 plan only existed to fit
igem's 144-vCPU ceiling.

## Cost estimate

**Spot price varies 1.8x across AZs** ($1.509 in us-east-1f to $2.755 in 1a),
and diversifying for capacity means paying a blended rate, not the cheapest.
c6i.32xlarge: cheap-AZ (1d/1f) $1.632/h | blended 6-AZ $2.225/h | on-demand $5.44/h.

| scenario | whole job | tail only (>2000 nt) |
|---|---|---|
| spot, us-east-1d/1f only | **$312** | $220 |
| spot, blended across 6 AZ | $425 | $300 |
| on-demand fallback | $1,039 | $734 |

Ancillary, sized for 24 instances x 8 h:

| item | cost |
|---|---|
| EBS, 40 GB gp3 x 24 | $0.85 |
| public IPv4 ($0 with an S3 VPC gateway endpoint) | $0.96 |
| S3 storage, 265 GB held 1 week | $1.42 |
| S3 requests | $0.05 |
| egress, 130 GB results (first 100 GB/month free) | $2.70 |
| **subtotal** | **$5.99** |

S3 ingress and S3<->EC2 traffic in-region are free, so staging costs nothing to
move. Fleet size does not change cost, only wall time.

| | total |
|---|---|
| **expected** (spot in 1d/1f + ancillary) | **~$318** |
| worst realistic (fully diversified spot) | ~$431 |
| if spot capacity is unavailable (on-demand) | ~$1,045 |

Choosing the tail-only split instead saves roughly $90-125 and reintroduces the
2000-nt split, two result sets, and dependence on watson. Not worth it at this
price.

**Runaway exposure: 24 instances left idle cost $53/h, or $1,281/day** — four
times the entire planned spend. This, not the compute bill, is the real
financial risk, hence self-termination plus a hard shutdown timer plus a
billing alarm.

## Phases

**Phase 1 — stage (~25 min).**
1. Stop both watson runners; clear claim dirs lacking a `.done` marker so those
   chunks are eligible again. Costs the ~20 in-flight partial chunks.
2. Upload to `s3://petadex-tmp/circs-staging/` (same account as the instances,
   so no cross-account IAM and no egress):
   - the 151 unclaimed `step2/chunks/chunk_*` (81 GB, ~18 min at 73 MB/s)
   - `Lebowski/` (73 MB: Scripts, model.pkl, CM/)
   - the `circpipe` conda env, **`conda-pack`ed** (~1 GB). Do NOT re-solve from
     conda-forge per instance: `model.pkl` carries `_sklearn_version 1.9.1` and
     a drifting solve would silently change predictions.
   Note `s3://petadex` **rejects multipart uploads** with these credentials
   (`AccessDenied` on `CreateMultipartUpload`), so it cannot be the staging
   bucket — `petadex-tmp` works.
3. Create a minimal instance profile: read `petadex-tmp/circs-staging/*`,
   write `petadex-tmp/circs-results/*`. No keys on the instances.

**Phase 2 — calibrate on ONE instance (~40 min). Do not skip.**
Launch a single c6i.32xlarge, run one chunk end to end, and check output rows
== input records. This also measures real throughput, since the 0.75
per-thread factor for c6i is my estimate, not a measurement. Size the fleet
from the measured number.

**Phase 3 — fleet.** Launch N instances as a **spot fleet diversified across
instance types and all 6 AZs** — a single-type request for 24-48 large
instances can fail on capacity. Static partition by `index mod N`, so no
cross-instance coordination is needed. Per instance, user-data: unpack env,
pull its shard, run `run_pipeline.py` with the current flags
(`--circular -j<vCPU> --cmsearch-cpu<vCPU> --model ... --dvr5-cm ...
--batch-size 50000`), upload each chunk's CSV on completion, **self-terminate
when its shard is done**.

**Phase 4 — merge.** Concatenate EC2 CSVs with watson's `step2/results/`;
identical 48-column header. Re-run the rows-out == records-in check per chunk
before trusting anything.

## Risks

| risk | handling |
|---|---|
| **Runaway cost from a forgotten fleet** — 48 instances is $72/h | Self-terminate on completion, plus a hard shutdown timer in user-data and a billing alarm. Highest-consequence risk here. |
| Spot capacity unavailable at size | Diversify types + all 6 AZs; fall back to on-demand (~2.7x, still ~$780). |
| Spot reclaimed mid-chunk | Per-chunk upload + static partition: lose <=1 chunk. |
| c6i 0.75 perf factor is an estimate | Phase 2 measures it before any money is committed at scale. |
| sklearn version drift | Ship the `conda-pack`ed env; never re-solve. |
| Rfam library race between workers | Private `--rfam-cache-dir` per worker, as watson already does. |
| RNAfold silent truncation | Keep the rows-out == records-in gate on every chunk. >32,000 nt circles are already parked in `02_length_split/gt6000/`. |
| watson results stranded when time expires | Push `step2/results/` to S3 too — it is the only copy. |

## Recommendation

24 x c6i.32xlarge on spot: **~8 h, ~$288**, whole remainder, no split. Phase 2
first to replace the estimated perf factor with a measured one. And push
watson's existing 150 chunks of results to S3 before its time runs out —
that is 53 GB that currently exists nowhere else.
