#!/bin/bash -e
set -o pipefail
# Download accessions for every TaxID in ../rce_edit/vle_ncbi_taxids.tsv
# from Nucleotide, Protein and Virus.
# Output: ../vle_genbank_rce/accessions/DATABASE_TAXID.accs
# Log:    ../vle_genbank_rce/accessions.log
# Run from bash/. Rerun resumes (TaxIDs with non-empty .accs are skipped).

mkdir -p ../vle_genbank_rce/accessions

for db in Nucleotide Protein Virus
do
	python3 ../py/gb_ncbi_get_accessions_by_taxid.py \
		--db $db \
		--taxid_file ../rce_edit/vle_ncbi_taxids.tsv \
		--outdir ../vle_genbank_rce/accessions \
		--skip_existing
done 2>&1 \
	| grep -v '^  [0-9]' \
	| tee ../vle_genbank_rce/accessions.log
