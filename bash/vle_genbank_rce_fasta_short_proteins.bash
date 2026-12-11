#!/bin/bash -e
set -o pipefail
# Convert ../vle_genbank_rce/big_gb_records/ProteinShort_*.gp -> .faa
# (short proteins 1-99 aa, see vle_genbank_rce_records_short_proteins.bash),
# defline >SHORTNAME_VERSION DEFINITION, SHORTNAME from ../rce_edit/vle_ncbi_taxids.tsv.
# Log: ../vle_genbank_rce/big_gb_records/fasta_short_proteins.log
# Run from bash/.

dir=../vle_genbank_rce/big_gb_records
for gp in $dir/ProteinShort_*.gp
do
	python3 ../py/gb_to_fasta.py \
		--taxids ../rce_edit/vle_ncbi_taxids.tsv \
		--input $gp \
		--output ${gp%.gp}.faa
done 2>&1 | tee $dir/fasta_short_proteins.log
