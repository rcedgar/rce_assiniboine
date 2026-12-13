#!/bin/bash
# Build diverse background families from the rod-like members, the same
# farthest-first way dez's own families were built.
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_background_null

~/miniconda3/envs/std/bin/python py/rbz_rodfam_build.py \
    --members-fa "$OUT/rodfam_members.fa" \
    --outdir "$OUT/rodfam" \
    --members 11 --jobs 24 2>&1 | tee "$OUT/rodfam_build.log"
