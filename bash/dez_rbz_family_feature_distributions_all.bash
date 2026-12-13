#!/bin/bash
# Per-family feature distributions with every decoy family shown separately,
# and the decoy pool weighted equally per family.
set -e
cd "$(dirname "$0")/.."
OUT=analyze_circle_features_per_family
mkdir -p "$OUT"
~/miniconda3/envs/std/bin/python py/rbz_family_feature_distributions_all.py \
    --folds big_output/controls_folds_100_per_family.tsv \
    --out "$OUT/family_feature_distributions_all.png" \
    --tsv "$OUT/family_feature_stats_all.tsv" 2>&1 | tee "$OUT/log_all.txt"
