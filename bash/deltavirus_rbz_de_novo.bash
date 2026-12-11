#!/bin/bash -e
# Can we find the two HDV ribozymes de novo, knowing only the MSA and its folds?
cd "$(dirname "$0")"
rotated=../deltavirus/msa_clusters/min_id60_rotated
~/miniconda3/envs/std/bin/python ../py/rod_window_cm_search.py \
	--msa $rotated/cluster1.muscle3_iters2.afa \
	--rnafold $rotated/cluster1_rnafold.txt \
	--window 80 --step 20 \
	--pairing-consensus-column-pct 60 --min-paired-pct 50 \
	--jobs 16 --cpu 8 \
	--out ../deltavirus_rbz_de_novo \
	"$@" 2>&1 | tee ../deltavirus_rbz_de_novo/run.log

# Does the window fold better on its own than its own composition explains? The
# rod cannot produce this signal, so it is the control the CM search needs.
~/miniconda3/envs/std/bin/python ../py/rod_window_mfe_zscore.py \
	--run ../deltavirus_rbz_de_novo \
	--msa $rotated/cluster1.muscle3_iters2.afa \
	2>&1 | tee -a ../deltavirus_rbz_de_novo/run.log

~/miniconda3/envs/std/bin/python ../py/plot_rod_window_cm.py \
	--run ../deltavirus_rbz_de_novo \
	--msa $rotated/cluster1.muscle3_iters2.afa \
	--gff ../deltavirus/Deltavirus.gff \
	--rotate $rotated/rotate.tsv \
	--title "Deltavirus: is any rod window matched across the rod by more than complementarity?" \
	--output ../deltavirus_rbz_de_novo/rod_window_cm.png \
	2>&1 | tee -a ../deltavirus_rbz_de_novo/run.log
