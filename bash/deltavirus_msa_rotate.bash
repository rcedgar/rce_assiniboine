#!/bin/bash -e

# Rotated FASTA per cluster, ready for multiple alignment.
# Input from deltavirus_msa_clusters.bash

min_id=$1	# e.g. 80

if [ -z "$min_id" ] ; then
	echo "$0: Missing arg"
	exit 1
fi

python3 ../py/msa_rotate_clusters.py \
	../deltavirus/Deltavirus.fna \
	../deltavirus/msa_clusters/min_id$min_id \
	../deltavirus/msa_clusters/min_id${min_id}_rotated
