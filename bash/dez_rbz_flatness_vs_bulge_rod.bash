#!/bin/bash
# flatness vs pct_bulge at finding ribozymes in real ROD data, on a uniform
# random sample of the dez length band. Both features from the same fold.
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_background_null

~/miniconda3/envs/std/bin/python py/rbz_flatness_vs_bulge_rod.py \
    --rodness "$OUT/rodness_allseqs.tsv" \
    --folds big_output/ROD_v1.1_dotbracket.tsv \
    --fasta big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa \
    --n 30000 \
    --out-fa "$OUT/fvb_sample.fa" \
    --out-tsv "$OUT/fvb_features.tsv" 2>&1 | tee "$OUT/fvb.log"

bin/cmsearch -o /dev/null --cpu 40 --tblout "$OUT/fvb_rbz.tbl" \
    data/small-2026-11-06.cm "$OUT/fvb_sample.fa"
echo "cmsearch done"
