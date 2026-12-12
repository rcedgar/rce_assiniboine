#!/usr/bin/env python3
"""Mean ungapped nucleotide length of each window, over the same evenly spaced
sequences py/rbz_window_mfe_zscore.py folds.

A window's size is in consensus columns; gaps mean the sequence actually folded
is shorter, and by a different amount in each cluster. The MFE Z-score has to be
normalised by what was folded, not by the nominal width.
"""
import argparse, os, statistics
GAPS = set("-.~")

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--manifest", required=True)
p.add_argument("--clusters", required=True)
p.add_argument("--out", required=True)
p.add_argument("--sequences", type=int, default=8)
a = p.parse_args()

rows, header = [], None
for line in open(a.manifest):
    f = line.rstrip("\n").split("\t")
    if header is None:
        header = f; continue
    rows.append(dict(zip(header, f)))

by = {}
for r in rows:
    by.setdefault(r["cluster"], []).append(r)

out = open(a.out, "w")
print("model", "nt_mean", "nt_min", "nt_max", sep="\t", file=out)
for cn in sorted(by, key=int):
    seqs, cur = [], []
    for line in open(os.path.join(a.clusters, f"cluster{cn}.afa")):
        if line.startswith(">"):
            if cur: seqs.append("".join(cur))
            cur = []
        elif line.strip(): cur.append(line.strip())
    if cur: seqs.append("".join(cur))
    idx = list(range(len(seqs)))
    if len(idx) > a.sequences:
        step = len(idx) / a.sequences
        idx = [int(i * step) for i in range(a.sequences)]
    for r in by[cn]:
        lo, hi = int(r["col_lo"]), int(r["col_hi"])
        ls = [sum(1 for c in seqs[k][lo:hi+1] if c not in GAPS) for k in idx]
        ls = [x for x in ls if x >= 20]
        if ls:
            print(r["model"], f"{statistics.fmean(ls):.1f}", min(ls), max(ls),
                  sep="\t", file=out)
out.close()
