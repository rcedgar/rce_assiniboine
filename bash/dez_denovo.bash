#!/bin/bash -e

# dez_denovo: diverse MSA clusters of the dez circles, consensus ORFs with de novo
# diagnostics, and MSA + conservation figures. See doc/dez_denovo_experiment_plan.md.
#
# Run from bash/. The all-vs-all is global, over all of nr97: an earlier version
# partitioned first with circuclust -cluster -id 0.6, but that put 47% of a
# center's >= 60% relatives in a different supercluster and left 5078 of 10944
# sequences as singletons, so the partition, not the clustering, decided the
# answer. The global search takes about a minute at 64 threads and the dense
# matrix is about 1 GB, so there is no reason to partition.
#
# Steps 1-2 are shared; steps 3-7 go to $out/min_id$min_id so a rerun at another
# min_id does not overwrite. Each step is skipped if its output is complete.
#
#   ./dez_denovo.bash          # min_id 60
#   ./dez_denovo.bash 70
#
# DENOVO_SRC and DENOVO_OUT override the input FASTA and the output root, so the
# same recipe can be run over a merged positive set without duplicating it. The
# output root must stay at the same directory depth, because step 7 reaches the
# repo root as ../../../ from $run/clusters.
#
#   DENOVO_SRC=../dez_rod_merged.fa DENOVO_OUT=../dez_rod_denovo ./dez_denovo.bash

min_id=${1:-60}         # min % identity of an MSA cluster member to its center
search_id=0.6           # all-vs-all threshold, the lowest likely to be meaningful
min_size=8              # min sequences in an MSA cluster
max_evalue=1e-3         # cmsearch E-value to call a known ribozyme
threads=64

if [ "$min_id" -lt 60 ] ; then
	echo "min_id $min_id is below the ${search_id} all-vs-all threshold, so pairs"
	echo "below 60% are missing from the matrix and the clusters would be wrong."
	exit 1
fi

py=~/miniconda3/envs/std/bin/python
denovo_src=${DENOVO_SRC:-../dez/dez.fa}
out=${DENOVO_OUT:-../dez_denovo}
run=$out/min_id$min_id
mkdir -p $out $run/clusters

########## 1. Remove redundancy
if [ ! -s $out/dez.nr97.fa ] ; then
	circuclust -cluster $denovo_src -id 0.97 -threads $threads \
		-centroids $out/dez.nr97.fa -tsvout $out/dez.nr97.tsv
fi
echo "nr97: $(grep -c '>' $out/dez.nr97.fa) sequences"

########## 2. Global all-vs-all
if [ ! -f $out/nr97.allvsall.done ] ; then
	time circuclust -search $out/dez.nr97.fa -db $out/dez.nr97.fa -id $search_id \
		-maxaccepts 100000 -maxrejects 100000 -threads $threads \
		-tsvout $out/nr97.allvsall.tsv > $out/nr97.allvsall.log 2>&1
	touch $out/nr97.allvsall.done
fi
echo "all-vs-all: $(wc -l < $out/nr97.allvsall.tsv) hits"

########## 3. Greedy diverse clusters, over everything at once
if [ ! -s $run/dez.clusters.tsv ] ; then
	time $py ../py/msa_diverse_clusters.py $out/nr97.allvsall.tsv $run/dez \
		--min_id $min_id --min_size $min_size 2>&1 | tee $run/diverse.log
fi

########## 4. Rotate members to the centroid of each cluster
if [ ! -s $run/rotated/rotate.tsv ] ; then
	time python3 ../py/msa_rotate_clusters.py $out/dez.nr97.fa $run/dez \
		$run/rotated > $run/rotate.log 2>&1
fi
grep WARNING $run/rotate.log || echo "no warn_id warnings"

########## 5. One FASTA per cluster, already numbered globally
for fa in $run/rotated/cluster*.fa ; do
	n=$(basename $fa .fa | sed 's/cluster//')
	cp -u $fa $run/clusters/cluster$n.fna
done
echo "$(ls $run/clusters/*.fna | wc -l) clusters"

########## 6. Known ribozymes, one cmsearch over every cluster sequence at once
# The sequences are searched doubled, so a ribozyme across the rotation origin
# is still found. See py/cluster_ribozyme_gff.py.
if [ ! -s $run/rbz_doubled.fa ] ; then
	python3 ../py/cluster_ribozyme_gff.py $run/clusters --doubled $run/rbz_doubled.fa
fi
if [ ! -f $run/rbz.done ] ; then
	time ../bin/cmsearch -o /dev/null --cpu $threads --tblout $run/rbz.tbl \
		../data/small-2026-11-06.cm $run/rbz_doubled.fa
	touch $run/rbz.done
fi
python3 ../py/cluster_ribozyme_gff.py $run/clusters --tbl $run/rbz.tbl \
	--max_evalue $max_evalue --summary $run/ribozymes.tsv | tee $run/ribozymes.log

########## 7. Per cluster: ORFs, MSA, fold, figure + ORF diagnostics
per_cluster() {
	set -e
	n=$1
	cd $run/clusters
	# Each step is skipped if its output is there, so the figure can be redrawn
	# without repeating reorf, muscle3 and RNAfold.
	if [ ! -s cluster$n.reorf.faa ] ; then
		reorf -getorfs cluster$n.fna -circular -mincodons 60 \
			-output cluster$n.reorf.faa > cluster$n.reorf.log 2>&1
	fi
	if [ ! -s cluster$n.afa ] ; then
		muscle3 -in cluster$n.fna -out cluster$n.afa -maxiters 2 -quiet
	fi
	if [ ! -s cluster$n.rnafold.txt ] ; then
		RNAfold --circ --noPS < cluster$n.fna > cluster$n.rnafold.txt
	fi
	python3 ../../../py/reorf_faa_to_gff.py cluster$n.reorf.faa cluster$n.reorf.gff
	cat cluster$n.reorf.gff cluster$n.rbz.gff > cluster$n.gff
	$py ../../../py/visualize_msa_and_gff.py --msa cluster$n.afa \
		--gff cluster$n.gff --rnafold cluster$n.rnafold.txt \
		--colors ribozyme=magenta --draw-on-top ribozyme \
		--orf-consensus-pct 25 --orf-tsv cluster$n.orfs.tsv \
		--title "dez cluster $n, min_id $min_id" \
		--output cluster$n.png > cluster$n.visualize.txt 2>&1
}
export -f per_cluster
export py run min_id
time ls $run/clusters/*.fna | sed 's/.*cluster//; s/\.fna//' \
	| xargs -P 16 -I{} bash -c "per_cluster {}"

########## 8. Summary tables
awk -v OFS='\t' 'FNR == 1 { n = FILENAME; sub(/.*cluster/, "", n); sub(/\..*/, "", n) }
	FNR == 1 && NR == 1 { print "cluster", $0 }
	FNR > 1 { print n, $0 }' \
	$(ls $run/clusters/cluster*.orfs.tsv | sort -V) > $run/orfs.tsv
awk -F'\t' 'NR == 1 || $NF == "yes"' $run/orfs.tsv > $run/candidate_orfs.tsv
echo "$(ls $run/clusters/*.fna | wc -l) clusters," \
	"$(awk 'END { print NR - 1 }' $run/orfs.tsv) consensus ORFs," \
	"$(awk 'END { print NR - 1 }' $run/candidate_orfs.tsv) candidates"
grep -h "whole-circle" $run/clusters/*.visualize.txt \
	| awk '{ n += $5; c++ } END { print n+0 " whole-circle ORFs dropped in " c+0 " clusters" }'
