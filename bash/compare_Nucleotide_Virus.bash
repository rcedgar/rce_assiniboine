#!/bin/bash -e
# Compare NCBI Virus vs. Nucleotide GenBank records in ../vle_genbank_rce/big_gb_records
# Report: ../vle_genbank_rce/compare_Nucleotide_Virus.txt
# Run from bash/.
python3 ../py/compare_Nucleotide_Virus.py \
	--dir ../vle_genbank_rce/big_gb_records \
	--out ../vle_genbank_rce/compare_Nucleotide_Virus.txt
