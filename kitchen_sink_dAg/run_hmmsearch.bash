#!/bin/bash -e

faa=../big_output/ROD_v1.1_all_reorf_fixed_labels.faa
hmmlib=../rce_dAg_kitchen_sink_hmmlib/rce_dAg_kitchen_sink.hmm

# domtblout cols	meaning
# 16–17	hmm from/to — position on the model
# 18–19	ali from/to — aligned region on the target sequence
# 20–21	env from/to — envelope on the target (a slightly wider, more reliable bound for extraction)

hmmsearch \
	-E 10 \
	--cpu 64 \
	--tblout kitchen_sink_orf_dAg.tbl \
	--domtblout kitchen_sink_orf_dAg.domtbl \
	$hmmlib \
	$faa \
	> /dev/null
