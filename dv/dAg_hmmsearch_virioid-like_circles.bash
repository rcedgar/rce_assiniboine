#!/bin/bash -e

faa=../big_output/virioid-like_circles.reorf.fa
hmm=../hmms/dAg_hmms_v1-2026-12-02.hmm
tbl=dAg_hmmsearch_v1_virioid-like_circles.reorf.tbl
labels=dAg_hmmsearch_v1_virioid-like_circles.reorf.labels
faaout=dAg_hmmsearch_v1_virioid-like_circles.faa

hmmsearch \
	--tblout $tbl \
	--domE 10 \
	--incE 10 \
	--incdomE 10 \
	--cpu 64 \
	$hmm \
	$faa \
	> /dev/null

cat $tbl \
	| grep -v "^#" \
	| sed "-es/ .*//" \
	> $labels

usearch \
	-fastx_getseqs $faa \
	-labels $labels \
	-label_prefix_match \
	-fastaout $faaout
