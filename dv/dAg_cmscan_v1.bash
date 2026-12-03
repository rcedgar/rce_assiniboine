#!/bin/bash -e

cd ../big_output

fna=dAg_hmmsearch_v1.fna
cm=../data/small-2026-11-06.cm

cmscan \
	--tblout dAg_cmscan_v1.tbl \
	$cm \
	$fna \
	> /dev/null

python ../py/dv_find_ambisense_rbzs.py \
	dAg_cmscan_v1.tbl \
	dAg_cmscan_v1.ambisense.tsv
