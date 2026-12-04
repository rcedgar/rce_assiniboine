#!/bin/bash -e

# For each straggler, take the final jackhmmer iteration alignment
# (../stragglers/jackhmmer/chk/N-LAST.sto), convert to FASTA, cluster at
# 90% identity with usearch -cluster_fast.
# Stragglers with >1 centroid: centroids -> ../stragglers/jackhmmer_pctid90_non_singletons/N.fa
# Others: straggler query sequence -> ../stragglers/jackhmmer_pctid90_singletons.fasta
# Run from bash/.

J=../stragglers/jackhmmer
NPAR=${NPAR:-40}
NS=../stragglers/jackhmmer_pctid90_non_singletons
SING=../stragglers/jackhmmer_pctid90_singletons.fasta

mkdir -p $J/final_fa $J/id90 $NS
rm -f $NS/*.fa $SING

N=$(ls $J/queries/*.fa | wc -l)

run_one() {
	i=$1
	last=$(ls $J/chk/$i-*.sto 2>/dev/null | sed "s/.*-\([0-9]*\)\.sto/\1/" | sort -n | tail -1)
	if [ -z "$last" ] ; then
		echo "WARNING no .sto for $i" >&2
		return
	fi
	python3 /watson/rnalab/robedgar/src/py/stock2fasta.py $J/chk/$i-$last.sto > $J/final_fa/$i.fa
	usearch -cluster_fast $J/final_fa/$i.fa -id 0.9 -threads 1 \
		-centroids $J/id90/$i.fa -quiet
}
export -f run_one
export J

seq 1 $N | xargs -P $NPAR -I{} bash -c 'run_one {}'

for i in $(seq 1 $N)
do
	nc=$(grep -c '^>' $J/id90/$i.fa 2>/dev/null || true)
	if [ "${nc:-0}" -gt 1 ] ; then
		cp $J/id90/$i.fa $NS/$i.fa
	else
		cat $J/queries/$i.fa >> $SING
	fi
done

echo "non-singletons: $(ls $NS | wc -l)"
echo "singletons: $(grep -c '^>' $SING)"
