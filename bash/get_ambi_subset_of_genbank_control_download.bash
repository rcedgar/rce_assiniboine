#!/bin/bash -e

mkdir -p ../ambi

python $py/genbank_get_subset_by_acc.py \
	../big_genbank/download.gb \
	$src/rce_assiniboine/big_output/control_ambivirus_genbank.accs \
	> ../ambi/ambivirus_controls.gb
