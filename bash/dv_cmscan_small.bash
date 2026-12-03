#!/bin/bash -e

cd ../dv

cmscan \
	--tblout dAg_v210114_search.ROD_E0.001_cmscan.tbl \
	../data/small-2026-11-06.cm \
	dAg_v210114_search.ROD_E0.001.fna \
	> /dev/null

python ../py/tbl2tsv.py dAg_v210114_search.ROD_E0.001_cmscan.tbl 20 \
	> dAg_v210114_search.ROD_E0.001_cmscan.tsv
