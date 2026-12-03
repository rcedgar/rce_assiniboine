#!/bin/bash -e

cd ../dv

python ../py/dv_select_90pctid_nt_representatives.py \
	> reps_90pctid.labels

usearch \
	-fastx_getseqs dv.fa \
	-labels reps_90pctid.labels \
	-fastaout reps_90pctid.fa
