#!/bin/bash
# Stage 1 of the rodness-matched background: screen the real candidate pool.
#
# The survey established the yield on a 2,000-cluster sample. This measures
# every cluster of size >= 16, which is the pool a background family can
# actually come from: a family needs about 8 to 15 members after dereplication
# at 85%, so smaller clusters cannot supply one. Writes a rodness per cluster;
# selection happens in stage 2, and rodness is re-measured there on the final
# dereplicated members, since something between pool and finished families
# depleted rod-likeness last time and the cause is not yet known.
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_background_null
SRC=big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa

~/miniconda3/envs/std/bin/python py/rbz_rodness_survey.py \
    --fasta "$SRC" \
    --clusters-tsv "$OUT/clusters.tsv" \
    --min-size 16 --n-clusters 100000 --seqs-per 4 --jobs 48 \
    --out "$OUT/rodness_screen.tsv" 2>&1 | tee "$OUT/rodness_screen.log"
