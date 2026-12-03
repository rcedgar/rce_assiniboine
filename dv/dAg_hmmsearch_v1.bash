#!/bin/bash -e

cd ../big_output

faa=ROD_v1.1_all_reorf_fixed_labels.faa
hmm=../hmms/dAg_hmms_v1-2026-12-02.hmm

hmmsearch \
	--tblout dAg_hmmsearch_v1.tbl \
	--domE 10 \
	--incE 10 \
	--incdomE 10 \
	--cpu 64 \
	$hmm \
	$faa \
	> /dev/null

python $py/tbl2tsv2.py \
	dAg_hmmsearch_v1.tbl 20 \
	> dAg_hmmsearch_v1.tsv

cat dAg_hmmsearch_v1.tbl \
	| grep -v "^#" \
	| sed "-es/_orf.*//" \
	> dAg_hmmsearch_v1.labels

usearch \
	-fastx_getseqs ~/assiniboine/rod/ROD_v1.1.fa \
	-labels dAg_hmmsearch_v1.labels \
	-label_prefix_match \
	-fastaout dAg_hmmsearch_v1.fna
