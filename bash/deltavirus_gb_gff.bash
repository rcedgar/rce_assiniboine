#!/bin/bash -e

# Collect complete-genome nucleotide records for the genus Deltavirus
# (NCBI TaxId 39759) from the downloaded GenBank records, and make a GFF with
# protein (CDS) and ribozyme coordinates.
#
# Ribozymes are annotated in only a handful of the GenBank records, so they are
# predicted with cmscan using data/small-2026-11-06.cm (which has the HDV
# ribozyme models) on the doubled sequence, so hits crossing the circular
# origin are found. Plus strand = genomic ribozyme, minus = antigenomic;
# ribozyme_type in GFF column 9.
#
# Run from bash/.

cd "$(dirname "$0")"

mkdir -p ../deltavirus

# The genus Deltavirus is nested inside the Ribozyviria (TaxId 2842242) download
IN=../vle_genbank_rce/big_gb_records/Nucleotide_2842242.gb

python3 ../py/deltavirus_extract_gb.py \
	$IN \
	../deltavirus/Deltavirus.gb \
	../deltavirus/Deltavirus.fna \
	../deltavirus/Deltavirus.x2.fna \
	../deltavirus/Deltavirus_gb_features.tsv

cmscan \
	--cpu 8 \
	--tblout ../deltavirus/Deltavirus_cmscan.tbl \
	../data/small-2026-11-06.cm \
	../deltavirus/Deltavirus.x2.fna \
	> ../deltavirus/Deltavirus_cmscan.out

python3 ../py/deltavirus_make_gff.py \
	../deltavirus/Deltavirus_gb_features.tsv \
	../deltavirus/Deltavirus_cmscan.tbl \
	../deltavirus/Deltavirus.fna \
	../deltavirus/Deltavirus.gff
