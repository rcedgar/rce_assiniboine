#!/bin/bash -e

# Jupiter plot with melt corona for MG711712: circle + pole-cut halves.

REPO=`git rev-parse --show-toplevel`
cd $REPO/corona

conda run -n std python $REPO/py/rnafold_melt_corona_plot.py \
	--acc MG711712 \
	--circle_pp "big_rnafold/MG711750_cluster_mfepairprobs_T{T}" \
	--cut_pp "big_rnafold/MG711750_polecut_mfepairprobs_T{T}" \
	--polecut out/MG711750_polecut.fna \
	--arc_temp 40 \
	--gff ../deltavirus/Deltavirus.gff \
	--msa out/MG711750_cluster.muscle3.afa \
	--out out/MG711712_melt_corona.png
