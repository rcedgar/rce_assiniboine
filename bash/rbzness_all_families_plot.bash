#!/bin/bash -e
# One figure: held-out (leave-one-family-out, noDV, z) rbzness per cluster.
cd ../rbzness_generalize
mkdir -p figures
conda run -n std python3 ../py/rbzness_all_families_plot.py \
  figures/all_families.png features/*.tsv
