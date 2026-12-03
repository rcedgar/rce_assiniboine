#!/bin/bash -e

cd ../dv

$src/mega/build-linux-native/muscle-aa \
	-align reps_90pctid_ORFs_protein_labels.fa \
	-output reps_90pctid_ORFs.muscle.afa

falabels reps_90pctid_ORFs.muscle.afa \
	> reps_90pctid_ORFs.muscle.labels
