#!/bin/bash -e

# -num_threads ignored if -subject

blastp \
	-query dAg_v210114_search.ROD_E0.001.fa \
	-subject dv_controls_orfs.fa \
	-evalue 1e-3 \
	-outfmt 6 \
	> blastp_hits.tsv
