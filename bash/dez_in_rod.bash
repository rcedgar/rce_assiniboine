#!/bin/bash -e
# Which contigs in dez/dez.circuclust_pctid90.fa are present in ROD v1.1?
# Circular contigs may be rotated, so the dez reference is doubled (seq+seq)
# and ROD contigs are mapped to it with minimap2.
# Run from bash/.

out=../dez_in_rod
mkdir -p $out

dez=../dez/dez.circuclust_pctid90.fa
rod=/watson/rnalab/robedgar/assiniboine/rod/ROD_v1.1.fa
threads=64

python3 ../py/circ_double_fasta.py $dez $out/dez_doubled.fa $out/dez_lengths.tsv

minimap2 -c -x asm20 -t $threads \
	$out/dez_doubled.fa $rod \
	> $out/hits.paf \
	2> $out/minimap2.log

python3 ../py/circ_paf_present.py \
	$out/dez_lengths.tsv $out/hits.paf $out/dez_in_rod.tsv \
	0.9 0.9 0.9
