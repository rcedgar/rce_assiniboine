#!/usr/bin/env python3
"""Round 2: refine the boundaries of each round-1 prediction.

Round 1 picks whole windows off a coarse grid and merges the overlaps, so its
intervals average 108 alignment columns against a 65-column ribozyme. That width
is not merely untidy, it is most of why the null is high: a wide interval covers
a locus by chance, so a permutation of the ranking recovers almost as much as the
real one. Narrowing the interval lowers the null, and the excess rises even if
recovery does not change at all.

Method. Within each round-1 interval, scan sub-alignments at a fine step and
several widths, fold each with RNAalifold, and keep the one with the highest
consensus base-pair density (pairs per column). Density, not the raw count: a
longer sub-window always accumulates more pairs, and the point is to find where
the structure is concentrated.

Two nulls are reported, because they answer different questions.

  unconditional  the refined interval is placed at random anywhere in its
                 cluster, matched for width. This scores the whole cascade,
                 round 1 and round 2 together.
  conditional    the refined interval is placed at random WITHIN its own round-1
                 interval, matched for width. This isolates what refinement adds
                 over round 1, and is the harder test: it asks whether the
                 refiner lands on the ribozyme rather than merely shrinking.

A locus counts as recovered when at least half its columns are covered.
"""

import argparse
import csv
import os
import random
import re
import statistics
import subprocess
from collections import defaultdict

GAPS = set("-.~")
RARE = {"new_vs5", "hairpin-meta", "twister-P1"}


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--clusters", default="dez_denovo/min_id60/clusters")
    p.add_argument("--predictions", default="dez_window_grid/predictions.tsv")
    p.add_argument("--rnaalifold", default=os.path.expanduser(
        "~/miniconda3/envs/std/bin/RNAalifold"))
    p.add_argument("--widths", default="40,50,60,70,80",
                   help="sub-window widths in consensus columns")
    p.add_argument("--step", type=int, default=5)
    p.add_argument("--pad", type=int, default=10,
                   help="columns of slack allowed outside the round-1 interval")
    p.add_argument("--symfrac", type=float, default=0.5)
    p.add_argument("--jobs", type=int, default=12)
    p.add_argument("--reps", type=int, default=300)
    p.add_argument("--seed", type=int, default=53)
    p.add_argument("--workdir", default="dez_window_grid/refine")
    p.add_argument("--out", default="dez_window_grid/predictions_refined.tsv")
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
        elif line:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return names, seqs


def alifold(path, exe):
    """model -> (n_pairs, length) for every alignment in a Stockholm file"""
    r = subprocess.run([exe, "--noPS", path], capture_output=True, text=True)
    out, name = {}, None
    for line in r.stdout.splitlines():
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split()[0]
        elif name and "=" in line and line.lstrip()[:1] in "(.<":
            ss = line.split()[0]
            out[name] = (ss.count("("), len(ss))
            name = None
    return out


def main():
    args = parse_args()
    os.makedirs(args.workdir, exist_ok=True)
    widths = [int(w) for w in args.widths.split(",")]

    pred = list(csv.DictReader(open(args.predictions), delimiter="\t"))
    loci = list(csv.DictReader(open(f"{args.grid}/rbz_loci.tsv"), delimiter="\t"))
    n_loci = len(loci)
    n_rare = sum(1 for l in loci
                 if (l["cms"].split(",")[0] if l["cms"] else "") in RARE)
    byc = defaultdict(list)
    for l in loci:
        byc[l["cluster"]].append(l)

    bypred = defaultdict(list)
    for p in pred:
        bypred[p["cluster"]].append(p)

    # ---- generate candidate sub-windows and fold them
    cand = defaultdict(list)          # (cluster, lo, hi) -> [(sublo, subhi, dens)]
    consmap = {}
    for cn in sorted(bypred, key=lambda x: int(x)):
        afa = os.path.join(args.clusters, f"cluster{cn}.afa")
        if not os.path.exists(afa):
            continue
        names, seqs = read_fasta(afa)
        nseq, alen = len(seqs), len(seqs[0])
        cons = [i for i in range(alen)
                if sum(s[i] in GAPS for s in seqs) < args.symfrac * nseq]
        consmap[cn] = cons
        col2k = {c: k for k, c in enumerate(cons)}
        sto_path = os.path.join(args.workdir, f"cluster{cn}.sto")
        index = {}
        with open(sto_path, "w") as sto:
            for p in bypred[cn]:
                lo, hi = int(p["col_lo"]), int(p["col_hi"])
                # consensus-column indices spanned, with a little slack
                ks = [k for c, k in col2k.items()
                      if lo - args.pad <= c <= hi + args.pad]
                if not ks:
                    continue
                k0, k1 = min(ks), max(ks)
                for w in widths:
                    if w > (k1 - k0 + 1):
                        continue
                    for a in range(k0, k1 - w + 2, args.step):
                        b = a + w - 1
                        clo, chi = cons[a], cons[b]
                        name = f"c{cn}_{lo}_{hi}_s{clo}_{chi}"
                        if name in index:
                            continue
                        rows = []
                        for nm, s in zip(names, seqs):
                            sub = s[clo:chi + 1]
                            if sum(1 for ch in sub if ch not in GAPS) >= 0.5 * w:
                                rows.append((nm, sub))
                        if len(rows) < 4:
                            continue
                        index[name] = (lo, hi, clo, chi)
                        print("# STOCKHOLM 1.0", file=sto)
                        print(f"#=GF ID {name}\n", file=sto)
                        wid = max(len(n) for n, _ in rows) + 2
                        for nm, sub in rows:
                            print(f"{nm:<{wid}}{sub}", file=sto)
                        print("//", file=sto)
        if not index:
            continue
        res = alifold(sto_path, args.rnaalifold)
        for name, (lo, hi, clo, chi) in index.items():
            if name not in res:
                continue
            npair, ln = res[name]
            if ln <= 0:
                continue
            cand[(cn, lo, hi)].append((clo, chi, npair / ln, npair))

    print(f"scanned {sum(len(v) for v in cand.values())} sub-windows "
          f"for {len(cand)} round-1 predictions")

    # ---- keep the densest sub-window per prediction
    refined = []
    for (cn, lo, hi), lst in cand.items():
        if not lst:
            continue
        clo, chi, dens, npair = max(lst, key=lambda t: (t[2], t[3]))
        refined.append(dict(cluster=cn, col_lo=clo, col_hi=chi,
                            width=chi - clo + 1, density=dens, n_pairs=npair,
                            r1_lo=lo, r1_hi=hi, r1_width=hi - lo + 1))
    for p in pred:                      # predictions with no candidate: keep as is
        key = (p["cluster"], int(p["col_lo"]), int(p["col_hi"]))
        if key not in cand or not cand[key]:
            refined.append(dict(cluster=p["cluster"], col_lo=int(p["col_lo"]),
                                col_hi=int(p["col_hi"]),
                                width=int(p["width"]), density=0.0, n_pairs=0,
                                r1_lo=int(p["col_lo"]), r1_hi=int(p["col_hi"]),
                                r1_width=int(p["width"])))

    with open(args.out, "w") as f:
        cols = ["cluster", "col_lo", "col_hi", "width", "density", "n_pairs",
                "r1_lo", "r1_hi", "r1_width", "known", "known_cm"]
        print(*cols, sep="\t", file=f)
        for r in sorted(refined, key=lambda r: (int(r["cluster"]), r["col_lo"])):
            hit = [l for l in byc[r["cluster"]]
                   if min(r["col_hi"], int(l["col_hi"]))
                   - max(r["col_lo"], int(l["col_lo"])) + 1 > 0]
            r["known"] = ",".join(h["locus"] for h in hit)
            r["known_cm"] = ",".join(sorted({h["cms"].split(",")[0]
                                             for h in hit if h["cms"]}))
            print(*[f"{r[c]:.4f}" if isinstance(r[c], float) else r[c]
                    for c in cols], sep="\t", file=f)

    # ---- score, against both nulls
    def score(intervals):
        cols = defaultdict(set)
        tp = fp = 0
        for cn, lo, hi in intervals:
            cols[cn].update(range(lo, hi + 1))
            if any(min(hi, int(l["col_hi"])) - max(lo, int(l["col_lo"])) + 1 > 0
                   for l in byc[cn]):
                tp += 1
            else:
                fp += 1
        found = rare = 0
        for l in loci:
            span = set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
            if len(span & cols[l["cluster"]]) >= 0.5 * len(span):
                found += 1
                if (l["cms"].split(",")[0] if l["cms"] else "") in RARE:
                    rare += 1
        return found / n_loci, rare / max(1, n_rare), fp / max(1, tp + fp)

    rng = random.Random(args.seed)
    r1 = [(p["cluster"], int(p["col_lo"]), int(p["col_hi"])) for p in pred]
    r2 = [(r["cluster"], r["col_lo"], r["col_hi"]) for r in refined]

    def null_uncond(iv):
        out = []
        for cn, lo, hi in iv:
            cons = consmap.get(cn)
            n = max(cons) if cons else hi
            w = hi - lo
            a = rng.randint(0, max(0, n - w))
            out.append((cn, a, a + w))
        return out

    def null_cond(rows):
        out = []
        for r in rows:
            w = r["col_hi"] - r["col_lo"]
            a = rng.randint(r["r1_lo"], max(r["r1_lo"], r["r1_hi"] - w))
            out.append((r["cluster"], a, a + w))
        return out

    def summarise(label, obs, nullf, reps=args.reps):
        s, rr, fp = obs
        NS, NR = [], []
        for _ in range(reps):
            a, b, _ = score(nullf())
            NS.append(a); NR.append(b)
        mu = statistics.fmean(NS)
        ge = sum(1 for x in NS if x >= s)
        print(f"{label:<34}{s:>7.3f}{mu:>7.3f}{s - mu:>+8.3f}"
              f"{(ge + 1) / (reps + 1):>7.3f}{100 * fp:>7.1f}{rr:>7.3f}"
              f"{rr - statistics.fmean(NR):>+7.3f}")

    w1 = statistics.median(h - l + 1 for _, l, h in r1)
    w2 = statistics.median(h - l + 1 for _, l, h in r2)
    print(f"\nmedian interval width: round 1 {w1:.0f} -> round 2 {w2:.0f} columns")
    print(f"\n{'design':<34}{'sens':>7}{'null':>7}{'excess':>8}{'p':>7}"
          f"{'FP%':>7}{'rare':>7}{'rexc':>7}")
    summarise("round 1", score(r1), lambda: null_uncond(r1))
    summarise("round 2, unconditional null", score(r2), lambda: null_uncond(r2))
    summarise("round 2, conditional null", score(r2), lambda: null_cond(refined))
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
