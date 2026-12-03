#!/bin/bash -e

cd ../big_output

hmmsearch \
	--tblout ../dv/rce_dAg_search.tbl \
	../dv/rce_dAg.hmm \
	RODs_plus_controls_uniques_length1200to2000.reorf.fa \
	> /dev/null

hmmsearch \
	--tblout ../dv/dAg_v210114_search.tbl \
	../hmms/dAg_v210114.hmm \
	RODs_plus_controls_uniques_length1200to2000.reorf.fa \
	> /dev/null

python ../py/tbl2tsv.py rce_dAg_search.tbl 20 \
	> rce_dAg_search.tsv

python ../py/tbl2tsv.py dAg_v210114_search.tbl 20 \
	> dAg_v210114_search.tsv
