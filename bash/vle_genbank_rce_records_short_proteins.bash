#!/bin/bash -e
set -o pipefail
# Supplement to vle_genbank_rce_records.bash, which wrongly applied --minlen 100
# to proteins as well as nucleotides. This downloads the missing short proteins
# (length 1-99 aa) for every ../vle_genbank_rce/accessions/Protein_TAXID.accs
# to ../vle_genbank_rce/big_gb_records/ProteinShort_TAXID.gp (GenPept).
# Name ends in _TAXID so gb_to_fasta.py can parse it; prefix ProteinShort_ does
# not match the Protein_*.gp glob in vle_genbank_rce_fasta.bash.
# Log: ../vle_genbank_rce/big_gb_records/records_short_proteins.log
# Run from bash/. Rerun resumes (records already in an output file are skipped).

dir=../vle_genbank_rce/big_gb_records

for accs in ../vle_genbank_rce/accessions/Protein_*.accs
do
	taxid=$(basename $accs .accs)
	taxid=${taxid#Protein_}
	python3 ../py/gb_ncbi_download_records.py \
		--db Protein \
		--accs $accs \
		--out $dir/ProteinShort_$taxid.gp \
		--minlen 1 \
		--maxlen 99
done 2>&1 \
	| grep --line-buffered -v '^  [0-9]' \
	| tee $dir/records_short_proteins.log
