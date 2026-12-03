#!/bin/bash -e

cd ../ambi

cat ambivirus.reorf.rce_edit.fa \
	| sed "-es/^\([^ ]*\) .*\(orf[^ ]*\).*/\1_\2/" \
	> ambivirus.reorf.rce_edit.fa

hmmsearch \
	--tblout AmRdRp_chong.tbl \
	../hmms/AmRdRp_chong.hmm \
	ambivirus.reorf.rce_edit.fa \
	> /dev/null

python $py/tbl2tsv.py AmRdRp_chong.tbl 20 \
	| cut -f1 \
	> AmRdRp_chong_orf.labels

usearch \
	-fastx_getseqs ambivirus.reorf.rce_edit.fa \
	-labels AmRdRp_chong_orf.labels \
	-label_prefix_match \
	-fastaout AmRdRp_chong_orfs.fa

hmmalign \
	--outformat a2m \
	../hmms/AmRdRp_chong.hmm \
	AmRdRp_chong_orfs.fa \
	> AmRdRp_chong_orfs.a2m

python $py/a2m_delete_inserts.py \
	AmRdRp_chong_orfs.a2m \
	> AmRdRp_chong_orfs.delete_inserts.afa
