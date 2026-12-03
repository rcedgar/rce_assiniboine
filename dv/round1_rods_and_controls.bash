#!/bin/bash -e

cat \
	dv_control_orfs_protein_labels.fa \
	round1_dAg_and_ambisense.orfs.faa \
	> round1_rods_and_controls.faa

usearch \
	-cluster_fast round1_rods_and_controls.faa \
	-id 0.9 \
	-uc round1_rods_and_controls.uclust_pctid90.uc \
	-centroids round1_rods_and_controls.uclust_pctid90.fa
