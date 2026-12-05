#!/bin/bash
# aa seqs of MCL cluster C0 on the contigs of candidate family G1. Run from bash/.
set -euo pipefail
D=../merge_tsvs_circles_dAg_rdrp_rbz
OUT=$D/novel_circ_virus_candidates
python3 ../py/extract_family_cluster_faa.py \
  $D/ambi_rbz_no_orf_mcl/I2.members.tsv \
  $D/ambi_rbz_no_orf_mcl/input.faa \
  $OUT/novel_circ_virus_candidates_members.tsv \
  G1 C0 \
  > $OUT/C0_G1.faa
grep -c '^>' $OUT/C0_G1.faa
