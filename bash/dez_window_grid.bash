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
# DOUBLED so an element crossing the rotation origin is still found. This step
# was missing here, so a run against a fresh output directory silently searched
# nothing: nhmmer found no database, every .tbl came back empty and the scorer
# reported 0 cross-cluster hits rather than failing. py/rbz_build_doubled_db.py
# already existed for the background replicates; this just calls it.
if [ ! -s $out/db_doubled.fa ] ; then
	python3 ../py/rbz_build_doubled_db.py --clusters $clusters \
		--out $out/db_doubled.fa
fi
echo "search db: $(grep -c '^>' $out/db_doubled.fa) doubled sequences"

# 2. one profile HMM per window, one hmmbuild per cluster
# GRID_SCRATCH runs the search on a fast local filesystem. Under WSL the repo
# sits on /mnt/c, a 9p mount, and nhmmer there ran at 363% CPU across 32
# processes, about 11% each, because every read of the database and every .tbl
# write crossed the mount. Results are copied back, so the output is identical.
work=${GRID_SCRATCH:-$out}
if [ "$work" != "$out" ] ; then
	mkdir -p $work
	cp -u $out/db_doubled.fa $work/db_doubled.fa
	cp -u $out/cluster*.sto $work/
	for t in $out/cluster*.tbl ; do
		[ -e "$t" ] && cp -u $t $work/
	done
fi

search_cluster() {
	set -e
	py=~/miniconda3/envs/std/bin
	work=$GRID_WORK
	sto=$1
	cn=$(basename $sto .sto)
	if [ -s $work/$cn.tbl ] ; then
		return
	fi
	$py/hmmbuild --dna -o /dev/null $work/$cn.hmm $sto 2>/dev/null
	$py/nhmmer --cpu 2 --noali -E 1 --tblout $work/$cn.tbl.part -o /dev/null \
		$work/$cn.hmm $work/db_doubled.fa 2>/dev/null
	mv $work/$cn.tbl.part $work/$cn.tbl
}
export -f search_cluster
export GRID_WORK=$work

ls $work/cluster*.sto | xargs -P $threads -I{} bash -c "search_cluster {}"

if [ "$work" != "$out" ] ; then
	cp -u $work/cluster*.tbl $out/
fi

cat $out/cluster*.tbl > $out/all_hits.tbl
echo "hits: $(grep -vc '^#' $out/all_hits.tbl)"

# 3. the cross-cluster statistic, and scoring against the known ribozymes
python3 ../py/rbz_window_grid_score.py --manifest $out/manifest.tsv \
	--hits $out/all_hits.tbl --loci $out/rbz_loci.tsv --clusters $clusters --outdir $out | tee $out/score.txt
