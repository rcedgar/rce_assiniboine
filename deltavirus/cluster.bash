#!/bin/bash -e

circuclust \
	-cluster Deltavirus.fna \
	-id 0.9 \
	-centroids Deltavirus.circuclust_pctid90.fa \
	-tsvout Deltavirus.circuclust_pctid90.tsv

usearch \
	-cluster_fast Deltavirus.fna \
	-id 0.9 \
	-centroids Deltavirus.uclust_pctid90.fa \
	-uc Deltavirus.uclust_pctid90.uc
