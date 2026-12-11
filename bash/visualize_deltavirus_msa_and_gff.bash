#!/bin/bash -e

# Deltavirus MSA with GFF annotations, one pixel per letter.
# The MSA sequences are rotated relative to the GFF, hence --rotate.

rotated=../deltavirus/msa_clusters/min_id60_rotated

~/miniconda3/envs/std/bin/python ../py/visualize_msa_and_gff.py \
	--msa $rotated/cluster1.muscle3_iters2.afa \
	--gff ../deltavirus/Deltavirus.gff \
	--rotate $rotated/rotate.tsv \
	--rnafold $rotated/cluster1_rnafold.txt \
	--colors ribozyme=magenta,CDS=cyan,region=none \
	--title "GenBank Deltavirus" \
	--output ../deltavirus/visualize_msa_and_gff.png
