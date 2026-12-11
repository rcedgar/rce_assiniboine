#!/bin/bash -e

# Scatterplot of usearch vs circuclust identities (inputs from deltavirus/self.bash)

~/miniconda3/envs/std/bin/python ../py/deltavirus_plot_pctid_scatter.py \
	../deltavirus/Deltavirus.usearch_self_pctid70.tsv \
	../deltavirus/Deltavirus.circuclust_self_pctid70.tsv \
	../deltavirus/usearch_vs_circuclust_pctid70.png
