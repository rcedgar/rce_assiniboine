#!/bin/bash -e
# RNAalifold arm of the UCLUST A/B test, parallel over the per-cluster Stockholm
# files. Mirrors the diverse arm; only alifold_plus is needed, since the
# consensus base-pair count is taken from the plus strand.
cd "$(dirname "$0")/.."
out=uclust_window_grid
py=~/miniconda3/envs/std/bin/python
mkdir -p $out/alifold_parts
one() {
	py=~/miniconda3/envs/std/bin/python
	out=uclust_window_grid
	sto=$1; cn=$(basename $sto .sto)
	[ -s $out/alifold_parts/$cn.tsv ] && return
	$py py/rbz_window_alifold.py $sto > $out/alifold_parts/$cn.tsv
}
export -f one
ls $out/cluster*.sto | xargs -P 12 -I{} bash -c "one {}"
{ echo -e "model\ttotal\tenergy\tcovar\tn_pairs\tlen"
  for f in $out/alifold_parts/cluster*.tsv ; do tail -n +2 $f ; done
} > $out/alifold_plus.tsv
echo "alifold rows: $(( $(wc -l < $out/alifold_plus.tsv) - 1 ))"
