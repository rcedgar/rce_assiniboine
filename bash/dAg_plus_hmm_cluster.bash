#!/bin/bash -e
# Iterative usearch cluster -> muscle5 -> hmmbuild -> hmmsearch, removing hits.
# See claude_plans/dAg_plus_hmm_cluster.md. Run from bash/.

BIN=/home/bob/miniconda3/envs/std/bin

$BIN/python ../py/hmm_cluster.py \
	--input ../dv/combined_dAg_plus.uclust_pctid90.faa \
	--outdir ../dAg_plus_hmm_cluster \
	--id 0.5 \
	--evalue 1e-9 \
	--label_words 2 \
	--threads 16 \
	--usearch ../bin/usearch \
	--muscle /mnt/c/src/mega/build-linux-native/muscle-aa \
	--hmmbuild $BIN/hmmbuild \
	--hmmsearch $BIN/hmmsearch

cat ../dAg_plus_hmm_cluster/summary.tsv
