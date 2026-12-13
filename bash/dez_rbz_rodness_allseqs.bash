#!/bin/bash
# Per-sequence rodness for the whole ROD set, from the precomputed folds.
# Supersedes the 4-sequences-per-cluster screen: rodness becomes a property of
# a sequence, so rod-like MEMBERS can be selected from clusters that are not
# uniformly rod-like, which is what collapsed supply before.
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_background_null

~/miniconda3/envs/std/bin/python py/rbz_rodness_from_folds.py \
    --folds big_output/ROD_v1.1_dotbracket.tsv \
    --clusters-tsv "$OUT/clusters.tsv" \
    --min-cluster-size 8 --jobs 40 \
    --out "$OUT/rodness_allseqs.tsv" 2>&1 | tee "$OUT/rodness_allseqs.log"
