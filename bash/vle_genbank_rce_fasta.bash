#!/bin/bash -e
set -o pipefail
# Convert ../vle_genbank_rce/big_gb_records/Nucleotide_*.gb -> .fna
# and Protein_*.gp -> .faa, defline >SHORTNAME_VERSION DEFINITION,
# SHORTNAME from ../rce_edit/vle_ncbi_taxids.tsv. Run from bash/.

dir=../vle_genbank_rce/big_gb_records
for gb in $dir/Nucleotide_*.gb $dir/Protein_*.gp
do
	case $gb in
		*.gb) out=${gb%.gb}.fna ;;
		*.gp) out=${gb%.gp}.faa ;;
	esac
	python3 ../py/gb_to_fasta.py \
		--taxids ../rce_edit/vle_ncbi_taxids.tsv \
		--input $gb \
		--output $out
done 2>&1 | tee $dir/fasta.log
