#!/bin/bash -e

cd ../big_output

# all_reorf as opposed to longest_reorf used for aa clustering of all RODs
reorf \
	-getorfs ~/assiniboine/rod/ROD_v1.1.fa \
	-circular \
	-output ROD_v1.1_all_reorf.faa \
	-threads 64 \
	-log ROD_v1.1_all_reorf.log

# edit labels otherwise ORF number is lost in blast/cmscan/hmmsearch
echo "Editing labels..."
cat ROD_v1.1_all_reorf.faa \
	| sed "-es/^>\(.*\)_circle.*orf\([0-9]*\).*/>\1_orf\2/" \
	> ROD_v1.1_all_reorf_fixed_labels.faa
echo "Done."
