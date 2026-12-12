#!/bin/bash -e

# Leave-one-family-out test for round 1 of the de novo ribozyme search.
# Asks whether each known family is still recovered when its own members are
# stopped from supporting each other, which is the situation a genuinely novel
# family faces. See py/rbz_holdout_test.py for the design.
#
# Needs dez_window_grid/all_hits.tbl from bash/dez_window_grid.bash.

cd "$(dirname "$0")/.."

py=~/miniconda3/envs/std/bin/python
[ -x "$py" ] || py=python3

$py py/rbz_holdout_test.py \
    --grid dez_window_grid \
    --hits dez_window_grid/all_hits.tbl \
    --out dez_window_grid/holdout.tsv
