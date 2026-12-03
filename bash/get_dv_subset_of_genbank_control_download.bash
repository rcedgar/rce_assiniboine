#!/bin/bash -e

mkdir -p ../dv

python $py/genbank_get_subset_by_acc.py \
	../big_genbank/download.gb \
	$src/rce_assiniboine/big_output/control_ribozyvirus_genbank.accs \
	> ../dv/dv_controls.gb
