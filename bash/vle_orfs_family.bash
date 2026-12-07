#!/bin/bash -e
# Insert family name at start of labels in vle_orfs/*.faa,
# then split into one FASTA per family.
cd ../vle_orfs
for f in controls_vle_gb2aa controls_vle_gb2aa_reorf; do
	python3 ../py/vle_orfs_add_family.py family_gbntacc.tsv $f.faa ${f}_family.faa
	rm -f ${f}_family_*.faa
	awk -v pre=${f}_family_ '/^>/ { split(substr($0, 2), a, "_"); out = pre a[1] ".faa" } { print > out }' ${f}_family.faa
done
