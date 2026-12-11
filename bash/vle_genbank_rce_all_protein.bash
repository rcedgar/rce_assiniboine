#!/bin/bash -e
set -o pipefail
# Combine Protein_*.faa (>=100 aa) and ProteinShort_*.faa (1-99 aa) into
# all_Protein.faa, then cluster at 90% id with usearch.
# Deflines already carry SHORTNAME_ prefix from ../rce_edit/vle_ncbi_taxids.tsv
# (see vle_genbank_rce_fasta.bash, vle_genbank_rce_fasta_short_proteins.bash).
# Duplicate labels (e.g. same record under parent and child TaxID) are kept once.
# Run from bash/.

dir=../vle_genbank_rce/big_gb_records

cat $dir/Protein_*.faa $dir/ProteinShort_*.faa \
	| awk '/^>/ { keep = !seen[$1]++ } keep' \
	> $dir/all_Protein.faa

usearch -cluster_fast $dir/all_Protein.faa \
	-id 0.9 \
	-centroids $dir/all_Protein.pctid90.faa \
	-uc $dir/all_Protein.pctid90.uc

grep -c '>' $dir/all_Protein.faa $dir/all_Protein.pctid90.faa
