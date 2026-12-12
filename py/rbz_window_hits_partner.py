#!/usr/bin/env python3
"""Does a window's own model hit that window's rod partner?

This is a question about the models the window scan BUILDS, not about the
answer-key CMs in data/small-2026-11-06.cm. It matters because a rod duplex
makes a window and its partner approximate reverse complements, so nhmmer,
which searches both strands, might already be finding the partner. If it is,
then the two sides of a pair are not independent evidence and the recurrence
feature is partly double counting. If it is not, the partner is unseen by the
pipeline and a paired unit would be genuinely new information.

For each hit of model m in a sequence of m's OWN cluster, the hit is classified
by where it lands in that rod:

  self      overlaps the window's own position
  partner   overlaps (C - p) for p in the window, the rod partner
  other     somewhere else

C = 2 * e1 from rod_ends.tsv. The search database is doubled, seq+seq, so hit
coordinates are taken modulo the rod length.
"""

import argparse
import csv
import glob
import os
import sys
from collections import defaultdict

GAPS = set("-.~")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--clusters", default="dez_denovo/min_id60/clusters")
    p.add_argument("--hits", default=None)
    p.add_argument("--out", default="dez_window_grid/hits_vs_partner.tsv")
    return p.parse_args()


def read_fasta(path):
    names, seqs, cur = [], [], []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            names.append(line[1:].split()[0])
            cur = []
        else:
            cur.append(line)
    if cur:
        seqs.append("".join(cur))
    return names, seqs


def circ_overlap(a, b, L):
    """overlap length of two closed intervals on a circle of length L"""
    (a0, a1), (b0, b1) = a, b
    tot = 0
    for sh in (-L, 0, L):
        tot = max(tot, min(a1, b1 + sh) - max(a0, b0 + sh) + 1)
    return max(0, tot)


def main():
    args = parse_args()
    hits = args.hits or f"{args.grid}/all_hits.tbl"

    man = {}
    for r in csv.DictReader(open(f"{args.grid}/manifest.tsv"), delimiter="\t"):
        man[r["model"]] = (r["cluster"], int(r["col_lo"]), int(r["col_hi"]))
    ends = {}
    for r in csv.DictReader(open(f"{args.grid}/rod_ends.tsv"), delimiter="\t"):
        ends[r["acc"].split()[0]] = (int(r["length"]), float(r["end1"]))
    colmaps = {}
    for afa in sorted(glob.glob(f"{args.clusters}/cluster*.afa")):
        cn = os.path.basename(afa)[7:-4]
        names, aln = read_fasta(afa)
        for nm, seq in zip(names, aln):
            m, p = [], 0
            for ch in seq:
                if ch in GAPS:
                    m.append(-1)
                else:
                    m.append(p)
                    p += 1
            colmaps[(cn, nm.split()[0])] = m
    print(f"{len(man):,} models, {len(ends):,} rods, {len(colmaps):,} rows")

    cache = {}

    def intervals(model, acc):
        k = (model, acc)
        if k in cache:
            return cache[k]
        cn, lo, hi = man[model]
        cm = colmaps.get((cn, acc))
        e = ends.get(acc)
        r = None
        if cm is not None and e is not None:
            L, e1 = e
            pos = [cm[c] for c in range(lo, min(hi + 1, len(cm)))
                   if cm[c] >= 0]
            if len(pos) >= 10:
                own = (min(pos), max(pos))
                C = 2.0 * e1
                pp = [int(round(C - q)) % L for q in pos]
                r = (own, (min(pp), max(pp)), L)
        cache[k] = r
        return r

    cnt = defaultdict(int)
    for line in open(hits):
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 13:
            continue
        tgt, model, strand = f[0], f[2], f[11]
        if "|" not in tgt:
            continue
        tc, acc = tgt.split("|", 1)
        if model not in man or man[model][0] != tc[1:]:
            continue                                   # other-cluster hit
        iv = intervals(model, acc)
        if iv is None:
            continue
        own, part, L = iv
        a, b = int(f[6]), int(f[7])
        if a > b:
            a, b = b, a
        a, b = a % L, b % L
        if a > b:
            b += L
        hv = (a, b)
        hl = b - a + 1
        o_self = circ_overlap(hv, own, L) / hl
        o_part = circ_overlap(hv, part, L) / hl
        if o_self >= 0.5:
            cls = "self"
        elif o_part >= 0.5:
            cls = "partner"
        else:
            cls = "other"
        cnt[(strand, cls)] += 1

    print(f"\nsame-cluster hits of a window's own model, by where they land:")
    print(f"{'strand':>8}{'self':>12}{'partner':>12}{'other':>12}{'total':>12}")
    rows = []
    for st in ("+", "-"):
        s, p, o = (cnt[(st, k)] for k in ("self", "partner", "other"))
        t = s + p + o
        print(f"{st:>8}{s:>12,}{p:>12,}{o:>12,}{t:>12,}")
        rows.append((st, s, p, o, t))
    tp = sum(cnt[(st, "partner")] for st in "+-")
    tt = sum(cnt[k] for k in cnt)
    print(f"\npartner hits: {tp:,} of {tt:,} same-cluster hits "
          f"({tp / max(tt, 1):.2%})")
    with open(args.out, "w") as fh:
        print("strand\tself\tpartner\tother\ttotal", file=fh)
        for st, s, p, o, t in rows:
            print(f"{st}\t{s}\t{p}\t{o}\t{t}", file=fh)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
