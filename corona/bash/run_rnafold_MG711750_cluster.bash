#!/bin/bash -e

REPO=`git rev-parse --show-toplevel`

big_rnafold=$REPO/corona/big_rnafold
mkdir -p $big_rnafold
cd $big_rnafold

for T in `seq 0 10 100`
do
	echo
	echo
	echo === T=$T
	echo
	echo

	rdir=$big_rnafold/MG711750_cluster_rnafold_T$T
	pdir=$big_rnafold/MG711750_cluster_pairprobs_T$T

	rm -rf $rdir $pdir
	mkdir -p $rdir $pdir

	# RNAfold generates *.ps files in current directory
	#   whether we like it or not.
	cd $rdir

	echo "RNAfold T=$T rdir=$rdir"
	echo
	RNAfold \
		-j32 \
		--circ \
		-p $REPO/corona/out/MG711750_cluster_shortlabels.fna \
		-T $T \
		> RNAfold_T$T.txt \
		2> RNAfold_T$T.stderr.txt

	# echo "pairprobs T=$T pdir=$pdir"
	for x in `cat $REPO/corona/out/MG711750_cluster.accs`
	do
		python $REPO/py/rnafold_pairprobs.py $rdir/${x}_dp.ps \
			> $pdir/$x.txt
	done
done
