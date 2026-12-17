#!/bin/bash -e

# Does the HDV-trained rbzness formula generalize to other virioid families?
#   Plan: claude_plans/rbzness_generalize_families.md
#   Run from bash/. Outputs ../rbzness_generalize/, big files in
#   ../big_rbzness_generalize/.
#
# Per family: clusters at the HDV thresholds (circuclust 0.97 centroids, then
#   0.70), the TOPK largest clusters with >= MIN members (at most MAX
#   members each) are run through rbzness_cluster_pipeline.bash.

MIN=8
MAX=60
TOPK=3
MAXLEN=6000
THREADS=64

REPO=$(cd .. && pwd)
gen=$REPO/rbzness_generalize
fam=$gen/families
mkdir -p $fam
clusters=$gen/clusters.tsv
echo -e "name\tpath\tn_used\tn_cluster" > $clusters

# cluster_family NAME INPUT.fna ID97(yes/no) [MIN]
cluster_family() {
	# (local names: the circuclust wrapper uses the exported $src)
	local fname=$1 finput=$2 two_step=$3 fmin=${4:-$MIN}
	local d=$fam/$fname
	mkdir -p $d
	if [ ! -s $d/rotated70.fna ]; then
		local fsrc=$finput
		if [ $two_step = yes ]; then
			circuclust -cluster $finput -id 0.97 -threads $THREADS \
				-centroids $d/centroids97.fna -tsvout $d/clust97.tsv \
				> $d/clust97.log 2>&1
			fsrc=$d/centroids97.fna
		fi
		circuclust -cluster $fsrc -id 0.70 -threads $THREADS \
			-rotated $d/rotated70.fna -tsvout $d/clust70.tsv \
			> $d/clust70.log 2>&1
	fi
	python3 $REPO/py/rbzness_select_clusters.py $d/rotated70.fna $fname \
		$d/selected $fmin $MAX $TOPK $MAXLEN \
		| tee $d/selected.tsv >> $clusters
}

V=$REPO/big_vle_notgenbank_rce

cluster_family avsun $REPO/big_viroids_org/Benjamin-Lee-viroiddb-757a9e0/db/avsunviroidae.fasta yes
cluster_family mito $V/Lee2023_viroids/mito.fna no
# ambiviruses: largest 70% clusters have 7 members
cluster_family ambi $REPO/ambi/ambivirus.circuclust_rotated_pctid90.fa no 6
cluster_family obelisk $V/Zheludev2024_obelisk/obelisk_genomes.circuclust_pctid90.fna no

# dez: existing rotated clusters (dez_denovo, min_id60)
for k in 1 2 3
do
	f=$REPO/dez_denovo/min_id60/clusters/cluster$k.fna
	n=`grep -c '^>' $f`
	if [ $n -gt $MAX ]; then
		mkdir -p $fam/dez/selected
		awk -v max=$MAX -v n=$n 'BEGIN { step = n / max }
			/^>/ { i++; keep = (int((i - 1) % step) == 0 && kept < max); if (keep) kept++ }
			keep' $f > $fam/dez/selected/dez_c$k.fna
		f=$fam/dez/selected/dez_c$k.fna
	fi
	echo -e "dez_c$k\t$f\t`grep -c '^>' $f`\t$n" >> $clusters
done

# Run the pipeline on every selected cluster (skips clusters already done)
tail -n +2 $clusters | sort -u | while IFS=$'\t' read name path nused ncl
do
	if [ -s $gen/$name/rbzness_summary.tsv ] || [ -s $gen/$name/SKIPPED ]; then
		echo "$name: already done"
		continue
	fi
	./rbzness_cluster_pipeline.bash $name $path > $gen/$name.log 2>&1 < /dev/null \
		|| echo "$name: FAILED (see $gen/$name.log)"
done

# Combined summary
first=yes
for f in $gen/*/rbzness_summary.tsv
do
	if [ $first = yes ]; then head -1 $f; first=no; fi
	tail -n +2 $f
done > $gen/summary.tsv
for f in $gen/*/SKIPPED
do
	echo -e "`basename $(dirname $f)`\t`cat $f`"
done > $gen/skipped.tsv 2>/dev/null || true
cat $gen/summary.tsv
