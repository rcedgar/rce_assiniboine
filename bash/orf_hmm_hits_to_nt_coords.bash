#!/bin/bash -e

d=../kitchen_sink_dAg

python3 ../py/orf_hmm_hits_to_nt_coords.py \
	$d/kitchen_sink_orf_dAg_resolved.tsv \
	../big_output/ROD_v1.1_all_reorf_fixed_labels.faa \
	~/assiniboine/rod/ROD_v1.1.fa \
	$d/kitchen_dAg_strand_lo_hi.tsv \
	$d/kitchen_dAg_nt_hits.fna \
	$d/kitchen_dAg_nt_hits_xlat.faa

# Re-search translated nt segments to verify they still hit the dAg HMMs
hmmsearch \
	-E 10 \
	--cpu 64 \
	--tblout $d/kitchen_dAg_nt_hits_xlat.tbl \
	--domtblout $d/kitchen_dAg_nt_hits_xlat.domtbl \
	../rce_dAg_kitchen_sink_hmmlib/rce_dAg_kitchen_sink.hmm \
	$d/kitchen_dAg_nt_hits_xlat.faa \
	> /dev/null

n=$(grep -c '^>' $d/kitchen_dAg_nt_hits_xlat.faa)
m=$(grep -v '^#' $d/kitchen_dAg_nt_hits_xlat.tbl | awk '{print $1}' | sort -u | wc -l)
echo "$m / $n translated segments hit by >= 1 HMM"
