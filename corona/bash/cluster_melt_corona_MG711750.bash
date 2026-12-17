#!/bin/bash -e

# Cluster consensus of melting measures + ribozyme positions, MG711750 cluster.

REPO=`git rev-parse --show-toplevel`
cd $REPO/corona

conda run -n std python $REPO/py/rnafold_cluster_melt_corona_plot.py \
	--msa out/MG711750_cluster.muscle3.afa \
	--circle_pp "big_rnafold/MG711750_cluster_mfepairprobs_T{T}" \
	--cut_pp "big_rnafold/MG711750_polecut_mfepairprobs_T{T}" \
	--polecut out/MG711750_polecut.fna \
	--gff ../deltavirus/Deltavirus.gff \
	--name MG711750_cluster \
	--rbzness_report out/MG711750_cluster_rbzness_fits.txt \
	--model_out out/MG711750_cluster_rbzness_model.json \
	--summary_out out/MG711750_cluster_rbzness_summary.tsv \
	--out out/MG711750_cluster_melt_corona.png
