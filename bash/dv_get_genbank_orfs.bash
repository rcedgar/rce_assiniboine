#!/bin/bash -e

python ../py/gb_get_orfs.py \
	dv_controls.gb \
	> dv_controls_orfs.fa

cat dv_controls_orfs.fa \
	| sed '-es/^>.*\/protein_id="\(.*\)"/>\1/' \
	> dv_control_orfs_protein_labels.fa

usearch \
	-cluster_fast dv_control_orfs_protein_labels.fa \
	-id 0.9 \
	-uc dv_control_orfs_protein_labels.uclust_pctid90.uc
