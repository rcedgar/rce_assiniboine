#!/bin/bash -e

python3 ../py/compare_hmm_search_evalues.py \
	../dv/rce_dAg_search.tsv \
	../dv/dAg_v210114_search.tsv \
	1e-6 1e-3 \
	> ../dv/compare_dAg_hmm_search.txt

cat ../dv/compare_dAg_hmm_search.txt
