#!/bin/bash -e

cd ../big_output

fgrep circle dAg_cmscan_v1.ambisense.tsv | cut -f1 | sed "-es/_cir.*//" > ../dv/round1_dAg_and_ambisense.labels

fgrep -Ff ../dv/round1_dAg_and_ambisense.labels dAg_hmmsearch_v1.tbl | cut -f1 "-d " | sort | uniq > ../dv/round1_dAg_and_ambisense.orfs.labels

usearch -fastx_getseqs ../big_output/ROD_v1.1_all_reorf_fixed_labels.faa -labels round1_dAg_and_ambisense.orfs.labels -fastaout round1_dAg_and_ambisense.orfs.faa

falabels round1_dAg_and_ambisense.orfs.faa  | sed "-es/_orf.*//" | sort | uniq -d | tee round1_rods_with_two_dAg_orfs.labels
