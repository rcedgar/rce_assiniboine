#!/bin/bash -e
# Extract PUBMED / doi / html / journal references for VLE control GenBank
# records (controls_vle_genbank.accs subset of download.gb).
# Run from bash/.

python3 ../py/genbank_literature.py \
	../big_genbank/download.gb \
	../big_genbank/controls_vle_genbank.accs \
	../big_genbank/literature.tsv
