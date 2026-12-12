#!/bin/bash -e

# Why the all-vs-all cluster construction is worth its cost: compare the
# pairwise identity spread of the top clusters from UCLUST-style clustering
# against msa_diverse_clusters.py, on the same sequences at the same threshold.
#
# Both take the whole >=60% ball around their center (nothing is discarded as
# redundant once the input is 97% dereplicated), so the only difference between
# them is which sequence is the center. See py/dez_cluster_identity_hist.py.
#
# Needs dez_denovo/dez.nr97.fa and nr97.allvsall.tsv from bash/dez_denovo.bash.

cd "$(dirname "$0")/.."

out=dez_cluster_quality
py=~/miniconda3/envs/std/bin/python
[ -x "$py" ] || py=python3

mkdir -p $out

# UCLUST side. -maxrejects is set high so its centroid search is not cut short:
# the comparison is about which centroid gets chosen, not about search depth.
if [ ! -s $out/uclust60.tsv ] ; then
	time circuclust -cluster dez_denovo/dez.nr97.fa -id 0.6 \
		-maxrejects 100000 -threads 64 \
		-tsvout $out/uclust60.tsv > $out/uclust60.log 2>&1
fi
echo "uclust clusters: $(awk -F'\t' '$1=="C"' $out/uclust60.tsv | wc -l)"

$py py/dez_cluster_identity_hist.py --outdir $out
