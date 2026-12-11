#!/bin/bash -e

# Diverse clusters for multiple alignment at several cluster radii.
# Input from deltavirus_allvsall_pctid50.bash

outdir=../deltavirus/msa_clusters
mkdir -p $outdir

for min_id in 60 70 80 85
do
	~/miniconda3/envs/std/bin/python ../py/msa_diverse_clusters.py \
		../deltavirus/Deltavirus.circuclust_allvsall_pctid50.tsv \
		$outdir/min_id$min_id \
		--min_id $min_id \
		--min_size 4
done
