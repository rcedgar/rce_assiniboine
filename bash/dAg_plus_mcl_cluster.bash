#!/bin/bash -e
# All-vs-all blastp + MCL clustering of dAg_plus proteins at several inflations.
# Run from bash/.

BIN=/home/bob/miniconda3/envs/std/bin
PY=$BIN/python
IN=../dv/combined_dAg_plus.uclust_pctid90.faa
OUT=../dAg_plus_mcl_cluster
EVALUE=1e-3
INFLATIONS="1.4 2 3 4 6"

mkdir -p $OUT

# Unique labels: blast truncates at first space and some contigs have
# several ORFs, so join first two words ("contig orf3" -> "contig_orf3").
awk '/^>/ { if (NF>1) { print $1"_"$2 } else { print $1 }; next } { print }' \
	$IN > $OUT/input.faa
grep '^>' $IN | sed 's/^>//' \
	| awk -F' ' '{ lab = (NF>1) ? $1"_"$2 : $1; print lab "\t" $0 }' \
	> $OUT/label_to_header.tsv

$BIN/makeblastdb -in $OUT/input.faa -dbtype prot -out $OUT/blastdb > $OUT/makeblastdb.log

$BIN/blastp \
	-query $OUT/input.faa \
	-db $OUT/blastdb \
	-evalue $EVALUE \
	-max_target_seqs 10000 \
	-num_threads 32 \
	-outfmt 6 \
	> $OUT/blastp_all_vs_all.tsv

# Standard MCL blast recipe: weight = -log10(evalue), capped at 200, symmetrized
cut -f 1,2,11 $OUT/blastp_all_vs_all.tsv \
	| $BIN/mcxload -abc - --stream-mirror --stream-neg-log10 -stream-tf 'ceil(200)' \
		-o $OUT/seq.mci -write-tab $OUT/seq.tab

for I in $INFLATIONS
do
	tag=$(echo $I | tr -d .)
	$BIN/mcl $OUT/seq.mci -I $I -te 8 -o $OUT/out.seq.mci.I$tag 2> $OUT/mcl.I$tag.log
	$BIN/mcxdump -icl $OUT/out.seq.mci.I$tag -tabr $OUT/seq.tab -o $OUT/clusters.I$tag.txt
done

# Cluster quality / granularity summary
$BIN/clm info $OUT/seq.mci $OUT/out.seq.mci.I* > $OUT/clm_info.txt
$BIN/clm dist --chain $OUT/out.seq.mci.I* > $OUT/clm_dist.txt

# Representative per cluster for each inflation
rm -f $OUT/summary.tsv
for I in $INFLATIONS
do
	tag=$(echo $I | tr -d .)
	$PY ../py/mcl_cluster_reps.py \
		$OUT/blastp_all_vs_all.tsv $OUT/input.faa $OUT/clusters.I$tag.txt $OUT/I$tag \
		>> $OUT/summary.tsv
done
cat $OUT/summary.tsv

# FASTA per I=1.4 cluster with >= 6 members
mkdir -p $OUT/I14_clusters_ge6
awk -F'\t' -v dir=$OUT/I14_clusters_ge6 '
	FNR==NR { if (FNR>1 && $2>=6) { n=split($4, m, ","); for (i=1;i<=n;i++) cl[m[i]]=$1 }; next }
	/^>/ { lab=substr($1,2); out = (lab in cl) ? dir "/" cl[lab] ".faa" : "" }
	out != "" { print > out }
' $OUT/I14.clusters.tsv $OUT/input.faa
