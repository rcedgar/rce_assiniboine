#!/bin/bash -e
# RNAalifold and rod geometry for the VLE window grid: the two inputs rbzness
# needs beyond the cross-cluster search. structure comes from the RNAalifold
# consensus pair count, and self_paired/end_dist are the rod-geometry
# covariates the per-width residualisation removes before scoring.
#
# Run on a Linux filesystem. Under WSL the repo is on /mnt/c, a 9p mount, where
# the nhmmer step ran at 363% CPU across 32 processes; staged on ext4 the same
# work ran at about 11,600%.
cd "$(dirname "$0")/.."
OUT=vle_window_grid
WORK=${GRID_SCRATCH:-/tmp/claude-1000/s/813319350404/vlegrid}
py=~/miniconda3/envs/std/bin/python
threads=${GRID_THREADS:-56}
mkdir -p $WORK/alifold_parts

alifold_one() {
	set -e
	py=~/miniconda3/envs/std/bin/python
	sto=$1
	cn=$(basename $sto .sto)
	[ -s $AF_WORK/alifold_parts/$cn.tsv ] && return
	$py $AF_REPO/py/rbz_window_alifold.py $sto \
		> $AF_WORK/alifold_parts/$cn.tsv.part
	mv $AF_WORK/alifold_parts/$cn.tsv.part $AF_WORK/alifold_parts/$cn.tsv
}
export -f alifold_one
export AF_WORK=$WORK AF_REPO=$PWD

if [ ! -s $OUT/alifold_plus.tsv ] ; then
	ls $WORK/cluster*.sto | xargs -P $threads -I{} bash -c "alifold_one {}"
	{ printf 'model\ttotal\tenergy\tcovar\tn_pairs\tlen\n'
	  for f in $WORK/alifold_parts/cluster*.tsv ; do tail -n +2 $f ; done
	} > $OUT/alifold_plus.tsv
fi
echo "alifold: $(( $(wc -l < $OUT/alifold_plus.tsv) - 1 )) windows folded"

if [ ! -s $OUT/end_dist.tsv ] ; then
	$py py/rbz_window_rod_geometry.py --clusters vle_denovo/min_id60/clusters \
		--manifest $OUT/manifest.tsv --outdir $OUT > $OUT/geometry.log 2>&1
fi
echo "geometry: $(( $(wc -l < $OUT/end_dist.tsv) - 1 )) windows"
