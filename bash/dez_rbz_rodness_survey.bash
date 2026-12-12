#!/bin/bash
# Is a rodness-matched background attainable from the ROD set, and at what
# screening cost? Samples clusters of size >= 8, folds a few sequences each,
# and reports the yield at dez-matched rodness thresholds.
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_background_null
SRC=big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa

~/miniconda3/envs/std/bin/python py/rbz_rodness_survey.py \
    --fasta "$SRC" \
    --clusters-tsv "$OUT/clusters.tsv" \
    --n-clusters 2000 --seqs-per 4 --jobs 32 \
    --out "$OUT/rodness_survey.tsv" 2>&1 | tee "$OUT/rodness_survey.log"
