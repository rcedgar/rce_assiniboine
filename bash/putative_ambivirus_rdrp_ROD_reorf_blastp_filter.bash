#!/bin/bash -e

# Keep blastp hits with E-value <= 1e-3
# Run from bash/

cd ../big_output

awk -F'\t' '$11 <= 1e-3' \
	putative_ambivirus_rdrp_ROD_reorf_blastp.tsv \
	> putative_ambivirus_rdrp_ROD_reorf_blastp_E1e-3.tsv
