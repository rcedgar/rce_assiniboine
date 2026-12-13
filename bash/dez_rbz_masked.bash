#!/bin/bash
# Score dez against itself with the known ribozymes masked out: the negatives
# are CM-free windows of the same families, so everything matches by
# construction. Measures localisation within a VLE, not genome-wide FP rate.
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_masked
mkdir -p "$OUT"
~/miniconda3/envs/std/bin/python py/rbz_dez_masked.py \
    --grid dez_window_grid \
    --out "$OUT/summary.tsv" \
    --candidates "$OUT/candidates.tsv" 2>&1 | tee "$OUT/log.txt"
