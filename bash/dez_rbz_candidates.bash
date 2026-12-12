#!/bin/bash -e

# Round 1 of the de novo ribozyme search: predictions, then a triaged candidate
# list. Assumes bash/dez_window_grid.bash has already built the window grid, the
# nhmmer cross-cluster table, the RNAalifold tables and the rod geometry.
#
# No ribozyme model is used to select anything. data/small-2026-11-06.cm is used
# twice, both times only to score: to label which predictions hit a known locus,
# and to check whether an unmatched prediction is a sub-threshold copy of a known
# ribozyme rather than a novel candidate.

cd "$(dirname "$0")/.."

grid=dez_window_grid
cm=data/small-2026-11-06.cm
py=~/miniconda3/envs/std/bin/python
[ -x "$py" ] || py=python3

mkdir -p $grid/fp_check

echo "=== 1. predictions"
$py py/rbz_round1_predict.py --grid $grid --out $grid/predictions.tsv

echo
echo "=== 2. loose CM check on the predictions that match no known locus"
# Some are sub-threshold hits to ribozymes the ground truth missed. Those are
# recoveries, not candidates, so they must be removed from the candidate list.
$py - "$grid" <<'EOF'
import csv, sys
GAPS = set("-.~")
g = sys.argv[1]
rows = [r for r in csv.DictReader(open(f"{g}/predictions.tsv"), delimiter="\t")
        if not r["known"]]
out = open(f"{g}/fp_check/fp_regions.fa", "w")
n = 0
for r in rows:
    cn, lo, hi = r["cluster"], int(r["col_lo"]), int(r["col_hi"])
    names, seqs, cur = [], [], []
    for line in open(f"dez_denovo/min_id60/clusters/cluster{cn}.afa"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            names.append(line[1:].split()[0]); cur = []
        elif line:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    step = max(1, len(seqs) // 4)
    for k in range(0, len(seqs), step):
        s = seqs[k]
        pre = sum(1 for c in s[:lo] if c not in GAPS)
        sub = "".join(c for c in s[lo:hi + 1] if c not in GAPS)
        full = "".join(c for c in s if c not in GAPS)
        a, b = max(0, pre - 30), min(len(full), pre + len(sub) + 30)
        if b - a >= 40:
            out.write(f">c{cn}_{lo}_{hi}|{names[k]}\n{full[a:b]}\n"); n += 1
out.close()
print(f"  {len(rows)} unmatched regions, {n} sequences with 30 nt flanks")
EOF

cmsearch --cpu 16 -E 100 \
    --tblout $grid/fp_check/fp_hits.tbl -o /dev/null \
    $cm $grid/fp_check/fp_regions.fa

echo
echo "=== 3. candidate report"
$py py/rbz_candidates_report.py --grid $grid --out $grid/candidates.txt

echo
echo "Wrote $grid/predictions.tsv and $grid/candidates.txt"
echo "Validate the design with: $py py/rbz_null_sweep.py"
