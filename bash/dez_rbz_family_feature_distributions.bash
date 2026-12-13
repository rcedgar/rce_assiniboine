#!/bin/bash
# Per-family distributions of the VLE filter features, with the filter's cuts
# drawn in, to see whether each cut separates a fragment peak or just clips a
# family that is low on the feature.
set -e
cd "$(dirname "$0")/.."
OUT=analyze_circle_features_per_family
mkdir -p "$OUT"
~/miniconda3/envs/std/bin/python py/rbz_family_feature_distributions.py \
    --folds big_output/controls_folds_100_per_family.tsv \
    --out "$OUT/family_feature_distributions.png" \
    --tsv "$OUT/family_feature_stats.tsv" 2>&1 | tee "$OUT/log.txt"
