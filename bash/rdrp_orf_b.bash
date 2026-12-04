#!/bin/bash -e

# Build HMM from ambivirus ORF B alignment, search RdRp ORFs (E<=10),
# add orf_b_evalue to rdrp_ambisense.tsv and write rdrp_combined_annotations.fev.

cd ../rdrp

hmmbuild --amino ../ambi/orf_b.hmm ../ambi/orf_b.muscle.afa > /dev/null

hmmsearch -E 10 --tblout rdrp_orf_b.tbl ../ambi/orf_b.hmm rdrp.fa > /dev/null

python3 ../py/rdrp_orf_b_annot.py \
	rdrp_orf_b.tbl \
	rdrp_cmscan.tbl \
	rdrp_ambisense.tsv \
	palm_annot.fev \
	rdrp_ambisense.orf_b.tsv \
	rdrp_combined_annotations.fev

mv rdrp_ambisense.orf_b.tsv rdrp_ambisense.tsv
