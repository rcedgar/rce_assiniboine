#!/bin/bash -e

cd ../big_output

fev=palm_annot.fev
rod=/watson/rnalab/robedgar/assiniboine/rod/ROD_v1.1.fa
fna=rdrp_rod.nfa
cm=../data/small-2026-11-06.cm

if [ ! -s $fna ] ; then
	python3 ../py/rdrp_rod_extract.py $fev $rod $fna
fi

if [ ! -s rdrp_cmscan.tbl ] ; then
	cmscan \
		--tblout rdrp_cmscan.tbl \
		$cm \
		$fna \
		> /dev/null
fi

python3 ../py/dv_find_ambisense_rbzs.py \
	rdrp_cmscan.tbl \
	rdrp_ambisense_rbzs.tsv

python3 ../py/rdrp_ambisense_annot.py \
	rdrp_ambisense_rbzs.tsv \
	rdrp.fa \
	$fev \
	rdrp_ambisense.tsv
