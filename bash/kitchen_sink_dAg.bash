#!/bin/bash -e

# Search ROD ORFs with kitchen-sink dAg HMM library (E<=10), extract ORFs + ROD nt,
# cmscan ribozymes, find ambisense, write per-contig summary TSV.

cd ../kitchen_sink_dAg

ROD=/watson/rnalab/robedgar/assiniboine/rod/ROD_v1.1.fa
MAXE=10

hmmsearch --cpu 64 -E $MAXE \
	--tblout kitchen_sink_orf_dAg.tbl \
	../rce_dAg_kitchen_sink_hmmlib/rce_dAg_kitchen_sink.hmm \
	../big_output/ROD_v1.1_all_reorf_fixed_labels.faa \
	> /dev/null

python3 ../py/kitchen_sink_dAg_extract.py \
	kitchen_sink_orf_dAg.tbl $MAXE \
	../big_output/ROD_v1.1_all_reorf_fixed_labels.faa \
	$ROD \
	kitchen_sink_orf_dAg_evalue_le_10.faa \
	kitchen_sink_ROD_dAg_evalue_le_10.fna

../bin/cmscan --cpu 64 \
	--tblout kitchen_sink_ROD_dAg_evalue_le_10_cmscan.tbl \
	../data/small-2026-11-06.cm \
	kitchen_sink_ROD_dAg_evalue_le_10.fna \
	> /dev/null

python3 ../py/dv_find_ambisense_rbzs.py \
	kitchen_sink_ROD_dAg_evalue_le_10_cmscan.tbl \
	kitchen_sink_ROD_dAg_evalue_le_10_ambisense.tsv

python3 ../py/kitchen_sink_dAg_tsv.py \
	kitchen_sink_orf_dAg.tbl $MAXE \
	kitchen_sink_ROD_dAg_evalue_le_10_cmscan.tbl \
	kitchen_sink_ROD_dAg_evalue_le_10_ambisense.tsv \
	kitchen_sink_dAg.tsv
