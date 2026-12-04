#!/bin/bash -e
# Search the non-iteration-1 ("small cluster") sequences from
# dAg_plus_hmm_cluster_seed2 against all seedN HMMs at E<=0.01; per sequence,
# take the best domain alignment and compute match-state coverage. Run from bash/.

BIN=/home/bob/miniconda3/envs/std/bin
IN=../dAg_plus_hmm_cluster_seed2
OUT=../dAg_plus_hmm_cluster_seed2_coverage
mkdir -p $OUT

# Sequences not removed in iteration 1
awk -F'\t' 'NR>1 && $2==1 {print $1}' $IN/assignments.tsv > $OUT/iter1_labels.txt
awk 'FNR==NR {skip[$1]=1; next}
	/^>/ {keep = !(substr($1,2) in skip)}
	keep' $OUT/iter1_labels.txt $IN/seqs1.fa > $OUT/small.fa

$BIN/python ../py/hmm_best_coverage.py \
	--hmm $IN/all.hmm \
	--fasta $OUT/small.fa \
	--out $OUT/best.tsv \
	--evalue 0.01 \
	--threads 16 \
	--hmmsearch $BIN/hmmsearch

# Stragglers: unassigned sequences (remaining.fa) without a >=50% coverage hit
awk -F'\t' 'NR>1 && $8>=0.5 {print $1}' $OUT/best.tsv > $OUT/cov50_labels.txt
awk 'FNR==NR {skip[$1]=1; next}
	/^>/ {keep = !(substr($1,2) in skip)}
	keep' $OUT/cov50_labels.txt $IN/remaining.fa > $OUT/stragglers.fa
grep -c '^>' $OUT/stragglers.fa
