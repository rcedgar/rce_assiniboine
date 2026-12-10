#!/bin/bash -e
# Merge dez/virioid-like_circles/*.fa (per ribozyme-pair files) into one
# deduplicated FASTA (identity up to rotation + reverse complement), with
# ribozyme family annotations on the defline.
# Run from bash/.

d=../dez/virioid-like_circles

python3 ../py/dez_vlc_dedup.py \
	$d \
	$d/deduped.fa \
	$d/deduped_members.tsv
