#!/bin/bash
# Candidate novel elements from merged circle dAg/RdRp/rbz TSV. Run from bash/.
set -euo pipefail
python3 ../py/report_candidate_novels.py \
  ../merge_tsvs_circles_dAg_rdrp_rbz/merge_tsvs_circles_dAg_rdrp_rbz.tsv \
  ../merge_tsvs_circles_dAg_rdrp_rbz
