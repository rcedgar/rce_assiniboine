#!/bin/bash
# Pull the rod-like, dez-length member sequences named in rodfam_members.tsv out
# of the rotated ROD FASTA, in one pass. One combined file with the cluster id in
# the header: 720 open handles is close enough to the limit to be worth avoiding,
# and the all-vs-all step reads per cluster anyway.
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_background_null

awk -F'\t' '
  NR==FNR { if (FNR>1) cl[$2]=$1; next }
  /^>/ {
    lab=substr($1,2); sub(/[ \t].*/,"",lab)
    keep=(lab in cl); if (keep) printf(">%s|%s\n", cl[lab], lab)
    next
  }
  keep { print }
' "$OUT/rodfam_members.tsv" \
  big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa \
  > "$OUT/rodfam_members.fa"

echo "extracted $(grep -c '^>' "$OUT/rodfam_members.fa") sequences"
