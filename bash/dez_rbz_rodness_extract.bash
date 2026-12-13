#!/bin/bash
# Stage 2a: pull every member of the rod-like clusters.
# Extracts at rodness <= 0.20 rather than dez's 0.13, so the stricter cut can
# still be applied downstream without a second pass over the 5.3 GB source.
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_background_null
SRC=big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa

~/miniconda3/envs/std/bin/python py/rbz_rodness_extract.py \
    --fasta "$SRC" --clusters-tsv "$OUT/clusters.tsv" \
    --screen "$OUT/rodness_screen.tsv" --max-rodness 0.20 \
    --min-members 16 --outdir "$OUT/rodpool" 2>&1 | tee "$OUT/rodness_extract.log"
