#!/bin/bash -e

cd ../big_output

cmsearch \
	-o /dev/null \
	--cpu 64 \
	--tblout ROD_v1.1_cmsearch_small-2026-11-06.tbl \
	~/rce_assiniboine/data/small-2026-11-06.cm \
	~/assiniboine/rod/ROD_v1.1.fa
