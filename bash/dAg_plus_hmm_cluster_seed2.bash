#!/bin/bash -e
# Iterative cluster -> align -> HMM -> expand seed with E<1e-10 hits -> re-align -> HMM,
# remove seed + hits E<1e-6.
# See claude_plans/dAg_plus_hmm_cluster.md. Run from bash/.

BIN=/home/bob/miniconda3/envs/std/bin

$BIN/python ../py/hmm_cluster.py \
	--input ../dv/combined_dAg_plus.uclust_pctid90.faa \
	--outdir ../dAg_plus_hmm_cluster_seed2 \
	--id 0.5 \
	--seed_evalue 1e-10 \
	--evalue 1e-6 \
	--label_words 2 \
	--threads 16 \
	--usearch ../bin/usearch \
	--muscle /mnt/c/src/mega/build-linux-native/muscle-aa \
	--hmmbuild $BIN/hmmbuild \
	--hmmsearch $BIN/hmmsearch

cat ../dAg_plus_hmm_cluster_seed2/summary.tsv
