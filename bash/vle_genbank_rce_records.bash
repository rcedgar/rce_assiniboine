#!/bin/bash -e
set -o pipefail
# Download flat-file records for every ../vle_genbank_rce/accessions/DB_TAXID.accs
# to ../big_gb_records/DB_TAXID.gb (Nucleotide, Virus: GenBank) or .gp (Protein: GenPept),
# excluding sequences shorter than 100 or longer than 10000 (bp or aa).
# Log: ../big_gb_records/records.log
# Run from bash/. Rerun resumes (records already in an output file are skipped).

mkdir -p ../big_gb_records

for accs in ../vle_genbank_rce/accessions/*.accs
do
	name=$(basename $accs .accs)
	db=${name%%_*}
	ext=gb
	if [ $db == Protein ] ; then
		ext=gp
	fi
	python3 ../py/gb_ncbi_download_records.py \
		--db $db \
		--accs $accs \
		--out ../big_gb_records/$name.$ext \
		--minlen 100 \
		--maxlen 10000
done 2>&1 \
	| grep --line-buffered -v '^  [0-9]' \
	| tee ../big_gb_records/records.log
