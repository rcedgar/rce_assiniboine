#!/bin/bash -e

# ORFs of the rotated cluster 1 sequences (reorf -getorfs) as GFF, then a figure
# of the MSA with the consensus ORFs. reorf ran on the rotated FASTA, so the ORF
# coordinates match the MSA rows and no --rotate is needed.

rotated=../deltavirus/msa_clusters/min_id60_rotated

python3 ../py/reorf_faa_to_gff.py \
	$rotated/cluster1.reorf.faa \
	$rotated/cluster1.reorf.gff

~/miniconda3/envs/std/bin/python ../py/visualize_msa_and_gff.py \
	--msa $rotated/cluster1.muscle3_iters2.afa \
	--gff $rotated/cluster1.reorf.gff \
	--rnafold $rotated/cluster1_rnafold.txt \
	--orf-consensus-pct 25 \
	--title "GenBank Deltavirus, reorf ORFs" \
	--output ../deltavirus/visualize_msa_and_reorf.png
