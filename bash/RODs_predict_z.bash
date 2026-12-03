#!/bin/bash -e

python ../py/predict_z_7cols.py \
	--input merged_compos_mfe_7cols.tsv \
	--output RODs_predict_z.tsv

