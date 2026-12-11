#!/bin/bash
# All-vs-all blastp + MCL clustering of reORF proteins from ambi_rbz_no_orf
# contigs (cm E-value sum < 1e-6), several inflations. Run from bash/.
set -euo pipefail

D=../merge_tsvs_circles_dAg_rdrp_rbz
IN=$D/ambi_rbz_no_orf_lt1e-6.reorf.faa
OUT=$D/ambi_rbz_no_orf_mcl
EVALUE=1e-3
INFLATIONS="1.4 2 3 4 6"
PY=python3

mkdir -p $OUT

# Unique labels: "contig orf3 ..." -> "contig_orf3"
awk '/^>/ { if (NF>1) { print $1"_"$2 } else { print $1 }; next } { print }' \
	$IN > $OUT/input.faa
grep '^>' $IN | sed 's/^>//' \
	| awk '{ lab = (NF>1) ? $1"_"$2 : $1; print lab "\t" $0 }' \
	> $OUT/label_to_header.tsv

makeblastdb -in $OUT/input.faa -dbtype prot -out $OUT/blastdb > $OUT/makeblastdb.log

blastp \
	-query $OUT/input.faa \
	-db $OUT/blastdb \
	-evalue $EVALUE \
	-max_target_seqs 10000 \
	-num_threads 64 \
	-outfmt 6 \
	> $OUT/blastp_all_vs_all.tsv

# MCL blast recipe: weight = -log10(evalue), capped at 200; mirrored edges,
# duplicates resolved by max (mcl --abc default).
awk -F'\t' '$1 != $2 { print $1"\t"$2"\t"$11; print $2"\t"$1"\t"$11 }' \
	$OUT/blastp_all_vs_all.tsv > $OUT/edges.abc

rm -f $OUT/summary.tsv
for I in $INFLATIONS
do
	tag=$(echo $I | tr -d .)
	mcl $OUT/edges.abc --abc --abc-neg-log10 -abc-tf 'ceil(200)' \
		-I $I -te 8 -o $OUT/clusters.I$tag.txt 2> $OUT/mcl.I$tag.log
	$PY ../py/mcl_cluster_reps.py \
		$OUT/blastp_all_vs_all.tsv $OUT/input.faa $OUT/clusters.I$tag.txt $OUT/I$tag \
		>> $OUT/summary.tsv
done
cat $OUT/summary.tsv
