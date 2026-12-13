#!/bin/bash
# Isolate the rodness contribution: same population, same length band, but NOT
# rod-like. Without this the 41% could be "viroid-sized circles are viroids".
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_background_null

~/miniconda3/envs/std/bin/python py/rbz_rodness_control_sample.py \
    --rodness "$OUT/rodness_allseqs.tsv" \
    --fasta big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa \
    --out "$OUT/rodctrl.fa" 2>&1 | tee "$OUT/rodctrl.log"

bin/cmsearch -o /dev/null --cpu 40 --tblout "$OUT/rodctrl_rbz.tbl" \
    data/small-2026-11-06.cm "$OUT/rodctrl.fa"
echo "cmsearch done"
