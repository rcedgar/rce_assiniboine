#!/bin/bash -e

# MFE pairs + ensemble probabilities (foldviewR method) from the existing
#   RNAfold -p outputs, for the circles and the pole-cut halves, T=0..100.
#   Output dirs *_mfepairprobs_T$T, same file format as *_pairprobs_T$T.

REPO=`git rev-parse --show-toplevel`
big_rnafold=$REPO/corona/big_rnafold

for set in cluster polecut
do
	for T in `seq 0 10 100`
	do
		rdir=$big_rnafold/MG711750_${set}_rnafold_T$T
		odir=$big_rnafold/MG711750_${set}_mfepairprobs_T$T
		rm -rf $odir
		mkdir -p $odir
		python3 $REPO/py/rnafold_mfe_pairprobs.py \
			$rdir/RNAfold_T$T.txt $rdir $odir
	done
done
