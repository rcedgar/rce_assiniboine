#!/bin/bash -e

# Round 1 of the de novo ribozyme cascade, on the dez clusters.
#
# A dense window grid over every cluster MSA (no pairing filter), each window
# built as a profile HMM and searched with nhmmer against all 2,000 cluster
# circles, doubled so an element crossing the rotation origin is found. The
# signal is cross-cluster: if clusters A and B are distant homologs then many
# windows of A hit B, so a window that hits other clusters when its neighbours
# do not is a localised conserved element rather than shared rod.
#
# nhmmer needs no calibration, so this round is cheap enough to be dense. The
# known ribozymes are used only to score the result, never to select windows.
#
# Run from bash/. Output in dez_window_grid/.

cd "$(dirname "$0")"

py=~/miniconda3/envs/std/bin
out=${GRID_OUT:-../dez_window_grid}
clusters=${GRID_CLUSTERS:-../dez_denovo/min_id60/clusters}
rbz=${GRID_RBZ:-../dez_denovo/min_id60/ribozymes.tsv}
threads=${GRID_THREADS:-8}

# 1. the grid, and the doubled search database
if [ ! -s $out/manifest.tsv ] ; then
	python3 ../py/rbz_window_grid.py --clusters $clusters \
		--ribozymes $rbz --outdir $out
fi

# 1b. the search database: every cluster member, labelled with its cluster and
# DOUBLED so an element crossing the rotation origin is still found. This was
# previously built by hand outside any script, so a run against a fresh output
# directory silently searched nothing: nhmmer found no database, every .tbl came
# back empty and the scorer reported 0 cross-cluster hits rather than failing.
if [ ! -s $out/db_doubled.fa ] ; then
	for fa in $clusters/cluster*.fna ; do
		cn=$(basename $fa .fna | sed 's/cluster//')
		awk -v cn=$cn '/^>/ { if (s != "") print s s
		                      print ">c" cn "|" substr($1, 2); s = ""; next }
		               { s = s $0 }
		               END { if (s != "") print s s }' $fa
	done > $out/db_doubled.fa
fi
echo "search db: $(grep -c '^>' $out/db_doubled.fa) doubled sequences"

# 2. one profile HMM per window, one hmmbuild per cluster
search_cluster() {
	set -e
	py=~/miniconda3/envs/std/bin
	out=${GRID_OUT:-../dez_window_grid}
	sto=$1
	cn=$(basename $sto .sto)
	if [ -s $out/$cn.tbl ] ; then
		return
	fi
	$py/hmmbuild --dna -o /dev/null $out/$cn.hmm $sto 2>/dev/null
	$py/nhmmer --cpu 2 --noali -E 1 --tblout $out/$cn.tbl -o /dev/null \
		$out/$cn.hmm $out/db_doubled.fa 2>/dev/null
}
export -f search_cluster
export GRID_OUT

ls $out/cluster*.sto | xargs -P $threads -I{} bash -c "search_cluster {}"

cat $out/cluster*.tbl > $out/all_hits.tbl
echo "hits: $(grep -vc '^#' $out/all_hits.tbl)"

# 3. the cross-cluster statistic, and scoring against the known ribozymes
python3 ../py/rbz_window_grid_score.py --manifest $out/manifest.tsv \
	--hits $out/all_hits.tbl --loci $out/rbz_loci.tsv --clusters $clusters --outdir $out | tee $out/score.txt
