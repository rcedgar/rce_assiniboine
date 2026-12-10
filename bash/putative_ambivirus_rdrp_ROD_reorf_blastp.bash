#!/bin/bash -e

# blastp ROD reORFs (query) vs putative ambivirus RdRp (db)
# Run from bash/

cd ../big_output

makeblastdb \
	-in ../putative_ambivirus/putative_ambivirus_rdrp.fa \
	-dbtype prot \
	-out blastdb/putative_ambivirus_rdrp

blastp \
	-query ROD_v1.1_all_reorf_fixed_labels.faa \
	-db blastdb/putative_ambivirus_rdrp \
	-evalue 10 \
	-outfmt 6 \
	-mt_mode 1 \
	-num_threads 64 \
	> putative_ambivirus_rdrp_ROD_reorf_blastp.tsv
