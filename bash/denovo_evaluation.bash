#!/bin/bash -e
# Rough sanity check for the decision whether to deploy the CMfinder de novo
# pipeline (claude_plans/cmfinder_denovo.md) on more diverged metagenomic data:
# does it find the same loci as data/small-2026-11-06.cm in this corpus?
# Uses existing outputs only (cmfinder_denovo/s3_w11/hits.tsv, motif instances,
# features) and the answer key vle_positive_set/rbz.tbl.
# Run from bash/. Output in ../denovo_evaluation/.
cd "$(dirname "$0")"
py=~/.conda/envs/std/bin/python
OUT=../denovo_evaluation
mkdir -p $OUT
$py ../py/denovo_eval_loci.py ../cmfinder_denovo ../vle_positive_set/rbz.tbl \
	../vle_positive_set/min_id60/dez.members.tsv $OUT 2> $OUT/loci.log
$py ../py/denovo_eval_plots.py $OUT
