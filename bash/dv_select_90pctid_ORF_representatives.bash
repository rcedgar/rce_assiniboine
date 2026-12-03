#!/bin/bash -e

cd ../dv

python3 ../py/dv_select_90pctid_ORF_representatives.py \
	dv_control_orfs_protein_labels.uclust_pctid90.uc \
	dv_controls_orfs.fa \
	> reps_90pctid_ORFs.fa

cat reps_90pctid_ORFs.fa \
	| sed '-es/^>.*\/protein_id="\(.*\)"/>\1/' \
	> reps_90pctid_ORFs_protein_labels.fa
