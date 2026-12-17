#!/bin/bash -e

# Cross-family tests of rbzness (null for in-family fits, leave-one-family-
#   out). Needs ./rbzness_generalize.bash to have run. Run from bash/.
#   Re-runs the cluster consensus step with --features_out --no_plot for
#   every finished cluster and for the HDV cluster, then
#   py/rbzness_cross_family.py.

REPO=$(cd .. && pwd)
gen=$REPO/rbzness_generalize
big=$REPO/big_rbzness_generalize
feat=$gen/features
mkdir -p $feat
PYSTD="conda run -n std python"

for d in $gen/*/
do
	name=`basename $d`
	[ -s $d/rbzness_summary.tsv ] || continue
	[ -s $feat/$name.tsv ] && continue
	echo "features $name"
	$PYSTD $REPO/py/rnafold_cluster_melt_corona_plot.py \
		--msa $d/members.muscle3.afa \
		--circle_pp "$big/$name/circle_mfepairprobs_T{T}" \
		--cut_pp "$big/$name/polecut_mfepairprobs_T{T}" \
		--polecut $d/polecut.fna \
		--gff $d/ribozymes.gff \
		--name $name \
		--features_out $feat/$name.tsv \
		--no_plot --out /dev/null > /dev/null 2>&1
done

if [ ! -s $feat/MG711750_cluster.tsv ]; then
	echo "features MG711750_cluster"
	c=$REPO/corona
	$PYSTD $REPO/py/rnafold_cluster_melt_corona_plot.py \
		--msa $c/out/MG711750_cluster.muscle3.afa \
		--circle_pp "$c/big_rnafold/MG711750_cluster_mfepairprobs_T{T}" \
		--cut_pp "$c/big_rnafold/MG711750_polecut_mfepairprobs_T{T}" \
		--polecut $c/out/MG711750_polecut.fna \
		--gff $REPO/deltavirus/Deltavirus.gff \
		--name MG711750_cluster \
		--features_out $feat/MG711750_cluster.tsv \
		--no_plot --out /dev/null > /dev/null 2>&1
fi

$PYSTD $REPO/py/rbzness_cross_family.py $gen/cross_family $feat/*.tsv
