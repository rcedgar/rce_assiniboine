#!/bin/bash
# Groups of multi-species circle contigs sharing cm pair + MCL ORF cluster. Run from bash/.
set -euo pipefail
D=../merge_tsvs_circles_dAg_rdrp_rbz
OUT=$D/novel_circ_virus_candidates
mkdir -p $OUT
python3 ../py/report_novel_circ_virus_candidates.py \
  $D/ambi_rbz_no_orf_extended.tsv \
  $D/ambi_rbz_no_orf_mcl/I2.members.tsv \
  $D/ambi_rbz_no_orf_mcl/input.faa \
  $OUT 30
