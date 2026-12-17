#!/bin/bash -e

# Linear RNAfold + pairprobs on the pole-cut segments
#   (two segments per circle, cut at consensus poles), see
#   py/rnafold_msa_consensus_equator_pole.py --polecut.

REPO=`git rev-parse --show-toplevel`

out=$REPO/corona/out
big_rnafold=$REPO/corona/big_rnafold
mkdir -p $big_rnafold

# Short labels ACC_NS / ACC_SN (RNAfold names *_dp.ps files by label)
awk -F';' '/^>/ { sub(/^seg=/, "", $2); print $1 "_" $2; next } { print }' \
	$out/MG711750_polecut.fna \
	> $out/MG711750_polecut_shortlabels.fna

grep '^>' $out/MG711750_polecut_shortlabels.fna \
	| sed 's/^>//' \
	> $out/MG711750_polecut.labels

for T in `seq 0 10 100`
do
	echo
	echo
	echo === T=$T
	echo
	echo

	rdir=$big_rnafold/MG711750_polecut_rnafold_T$T
	pdir=$big_rnafold/MG711750_polecut_pairprobs_T$T

	rm -rf $rdir $pdir
	mkdir -p $rdir $pdir

	# RNAfold generates *.ps files in current directory
	#   whether we like it or not.
	cd $rdir

	echo "RNAfold T=$T rdir=$rdir"
	echo
	RNAfold \
		-j32 \
		-p $out/MG711750_polecut_shortlabels.fna \
		-T $T \
		> RNAfold_T$T.txt \
		2> RNAfold_T$T.stderr.txt

	for x in `cat $out/MG711750_polecut.labels`
	do
		python $REPO/py/rnafold_pairprobs.py $rdir/${x}_dp.ps \
			> $pdir/$x.txt
	done
done
