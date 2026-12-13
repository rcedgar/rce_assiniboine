#!/bin/bash
# Does the window score generalise beyond hammerhead? dez is 92% hammerhead, so
# this splits the masked-dez benchmark by ribozyme type and corrects for the
# base-rate difference that makes raw top-1 misleading.
set -e
cd "$(dirname "$0")/.."
~/miniconda3/envs/std/bin/python py/rbz_masked_by_cm.py \
    --grid dez_window_grid \
    --out dez_rbz_masked/by_cm_family.tsv 2>&1 \
    | tee dez_rbz_masked/by_cm_family.log
