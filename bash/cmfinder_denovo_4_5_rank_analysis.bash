#!/bin/bash -e
# Stages 4 and 5 of claude_plans/cmfinder_denovo.md.
#   4. cmf_rank.py      CM-free features and de novo score per representative
#                       motif (no annotation read).
#   5. cmf_analysis.py  opens the answer key once: known/mixed/novel labels,
#                       per-family recovery (discarded vs clustered, with
#                       chance), tail precision with base rate, top tables.
#      cmf_plots.py     the four Question 3 figures.
# Run from bash/ after cmfinder_denovo_3_reach.bash.
# Output in ../cmfinder_denovo/s3_w11/ and ../cmfinder_denovo/analysis/.
cd "$(dirname "$0")"

OUT=${CMF_OUT:-../cmfinder_denovo}   # CMF_OUT=dir for a test run
py=~/.conda/envs/std/bin/python
threads=${THREADS:-200}

$py ../py/cmf_rank.py $OUT --threads $threads
$py ../py/cmf_analysis.py $OUT ../vle_positive_set/rbz.tbl \
	../vle_positive_set/min_id60/dez.members.tsv
$py ../py/cmf_plots.py $OUT
