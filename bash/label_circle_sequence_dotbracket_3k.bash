#!/bin/bash -e
# Random 1,000 each of circle / invrep / star (big_output/label_circle.tsv) with
# sequence (un-rotated to original orientation) and dot-bracket from ROD_v1.1_dotbracket.tsv.
cd "$(dirname "$0")"
python3 ../py/label_circle_sequence_dotbracket_sample.py \
	../big_output/label_circle.tsv \
	../big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa \
	~/assiniboine/meta/ROD_v1.1_dotbracket.tsv \
	1000 1 \
	> ../big_output/label_circle_sequence_dotbracket_3k.tsv
