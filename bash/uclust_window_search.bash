#!/bin/bash -e
# nhmmer arm of the UCLUST A/B test: one profile HMM per window, searched
# against the doubled UCLUST member set. Mirrors bash/dez_window_grid.bash
# step 2 exactly, so the two arms differ only in how the clusters were built.
cd "$(dirname "$0")/.."
py=~/miniconda3/envs/std/bin
out=uclust_window_grid
search_cluster() {
	set -e
	py=~/miniconda3/envs/std/bin
	out=uclust_window_grid
	sto=$1
	cn=$(basename $sto .sto)
	[ -s $out/$cn.tbl ] && return
	$py/hmmbuild --dna -o /dev/null $out/$cn.hmm $sto 2>/dev/null
	$py/nhmmer --cpu 2 --noali -E 1 --tblout $out/$cn.tbl -o /dev/null \
		$out/$cn.hmm $out/db_doubled.fa 2>/dev/null
}
export -f search_cluster
ls $out/cluster*.sto | xargs -P 24 -I{} bash -c "search_cluster {}"
cat $out/cluster*.tbl > $out/all_hits.tbl
echo "hits: $(grep -vc '^#' $out/all_hits.tbl)"
