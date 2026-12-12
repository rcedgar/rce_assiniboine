#!/bin/bash
# Is the apparent rod-like tail real, or noise in a median over 4 sequences?
# Re-measures the survey's low-rodness clusters, and a typical-rodness control
# set, with 12 sequences each. If the low set regresses toward the population
# median it was noise; if it holds, a rodness-matched background is attainable.
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_background_null
SRC=big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa
IDS=$OUT/rodness_recheck_ids.txt

~/miniconda3/envs/std/bin/python - "$OUT/rodness_survey.tsv" "$IDS" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
low = [r['cluster'] for r in rows if float(r['median_rodness']) <= 0.13]
mid = [r['cluster'] for r in rows if 0.20 <= float(r['median_rodness']) <= 0.27]
open(sys.argv[2], 'w').write('\n'.join(low + mid[:len(low)]) + '\n')
print(f'{len(low)} apparently rod-like (<=0.13) + {len(low)} typical controls')
PY

~/miniconda3/envs/std/bin/python py/rbz_rodness_survey.py \
    --fasta "$SRC" \
    --clusters-tsv "$OUT/clusters.tsv" \
    --only "$IDS" \
    --seqs-per 12 --jobs 32 \
    --out "$OUT/rodness_recheck.tsv" 2>&1 | tee "$OUT/rodness_recheck.log"
