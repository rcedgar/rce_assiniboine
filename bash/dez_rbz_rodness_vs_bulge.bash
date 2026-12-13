#!/bin/bash
# Add rodness to the VLE feature-selection analysis, per VLE family, to see
# whether it is biased toward rod-like VLEs as predicted.
set -e
cd "$(dirname "$0")/.."
~/miniconda3/envs/std/bin/python py/rbz_rodness_vs_bulge.py \
    --folds big_output/controls_folds_100_per_family.tsv \
    --features big_output/controls_folds_100_per_family_circle_features_VLE_excludes_discarded.tsv \
    --ranking analyze_circle_features_100_per_family/feature_ranking.tsv \
    --out analyze_circle_features_100_per_family/rodness_vs_bulge.tsv \
    2>&1 | tee analyze_circle_features_100_per_family/rodness_vs_bulge.log
