#!/bin/bash
# ambi_rbz_no_orf.tsv + mcl_cluster (I=2) + nr_species (circuclust 90%). Run from bash/.
set -euo pipefail
D=../merge_tsvs_circles_dAg_rdrp_rbz
python3 ../py/extend_ambi_rbz_no_orf.py \
  $D/ambi_rbz_no_orf.tsv \
  $D/ambi_rbz_no_orf_mcl/clusters.I2.txt \
  $D/ambi_rbz_no_orf_lt1e-6_contigs_circuclust_pctid90.tsv \
  > $D/ambi_rbz_no_orf_extended.tsv
