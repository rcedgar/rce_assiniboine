#!/bin/bash
# Stage 2b: dereplicate the rod-like clusters at 85% and measure the yield.
#
# This is the number the whole build turns on. The 24% of clusters that leave
# >= 8 survivors was measured on clusters of size >= 40; the rod-like pool
# reaches down to 16, where the rate is unknown and probably lower. Measuring
# it decides whether the matched background is a few hundred families or a few
# thousand, and so whether false-positive rates near 1e-4 are reachable.
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_background_null

~/miniconda3/envs/std/bin/python py/rbz_background_derep.py \
    --pool "$OUT/rodpool" --id 85 --jobs 48 \
    --out "$OUT/rodpool_survivors_85.tsv" 2>&1 | tee "$OUT/rodness_derep.log"
