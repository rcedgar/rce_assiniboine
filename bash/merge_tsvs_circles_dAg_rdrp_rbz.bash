#!/bin/bash
# Merge dAg / RdRp / ribozyme TSVs for circle contigs. Run from bash/.
set -euo pipefail
mkdir -p ../merge_tsvs_circles_dAg_rdrp_rbz
python3 ../py/merge_tsvs_circles_dAg_rdrp_rbz.py \
  ../big_output/label_circle.tsv \
  ../kitchen_sink_dAg/kitchen_dAg_strand_lo_hi.tsv \
  ../rdrp/palm_annot_label_aaseq_strand_lo_hi.tsv \
  ../big_output/ROD_v1.1_cmsearch_small-2026-11-06.tsv \
  /watson/rnalab/robedgar/assiniboine/meta/ROD_v1.1_SRARunInfo.tsv \
  > ../merge_tsvs_circles_dAg_rdrp_rbz/merge_tsvs_circles_dAg_rdrp_rbz.tsv
