#!/bin/bash -e
# Per-sequence held-out rbzness (leave-one-family-out, noDV, z) as hex
#   percentages: ../rbzness_generalize/rbzness_seqs_and_graphs.tsv
REPO=$(cd .. && pwd)
gen=$REPO/rbzness_generalize
specs=""
for f in $gen/features/*.tsv
do
	name=`basename $f .tsv`
	if [ $name == MG711750_cluster ]; then
		specs="$specs $name,$REPO/corona/out/MG711750_cluster.muscle3.afa,$REPO/corona/out/MG711750_polecut.fna,$f"
	else
		d=$gen/$name
		specs="$specs $name,$d/members.muscle3.afa,$d/polecut.fna,$f,$d/labels.tsv"
	fi
done
conda run -n std python3 $REPO/py/rbzness_seqs_and_graphs.py \
	$gen/rbzness_seqs_and_graphs.tsv $specs
