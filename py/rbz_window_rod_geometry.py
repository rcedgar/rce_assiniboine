#!/usr/bin/env python3
"""Rod geometry per window: self-paired fraction and distance to the rod ends.

These two covariates are what make the round-1 scores usable, and until now they
were computed ad hoc and never committed. This script regenerates both, for any
window grid, so the UCLUST and diverse arms can be measured the same way.

Why they are needed. A viroid-like circle folds as a long imperfect duplex, a
rod, in which position i pairs with roughly C - i for a constant C. Two things
follow, and both bias every structure score:

  self_paired  A window cut from the middle of a rod has its partners OUTSIDE
               itself, so folded alone it shows only local structure. Near the
               rod ends a window contains both halves of the duplex and folds
               extremely well for reasons that have nothing to do with function.
               self_paired is the fraction of a window's paired positions whose
               partner also falls inside the window, averaged over the cluster's
               sequences.

  end_dist     Distance from the window to the nearer rod end, 0 at an end and 1
               at the equator. Known ribozymes concentrate near the equator
               (hammerhead median 0.956), so this is informative as well as
               confounding, which is why it is residualised rather than filtered.

Locating the ends. For a rod, every pair (i, j) satisfies i + j = C, so all pairs
share the midpoint C/2 on the circle. The midpoint is ambiguous by half a
circumference, and the two branches, C/2 and C/2 + L/2, are exactly the two ends
of the rod. The pair of greatest circular separation sits at the equator and
gives the cleanest estimate of C. The spread of midpoints over all pairs measures
how rod-like the circle is at all, reported as rodness (0 is a perfect rod).
"""

import argparse
import os
import subprocess
import sys
from collections import defaultdict

GAPS = set("-.~")
OPEN, CLOSE = "([{<", ")]}>"


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--clusters", required=True,
                   help="directory of clusterN.afa and clusterN.fna")
    p.add_argument("--manifest", required=True, help="window grid manifest.tsv")
    p.add_argument("--outdir", required=True)
    p.add_argument("--rnafold", default=os.path.expanduser(
        "~/miniconda3/envs/std/bin/RNAfold"))
    p.add_argument("--jobs", type=int, default=16)
    p.add_argument("--max-seqs", type=int, default=12,
                   help="sequences sampled per cluster (default 12)")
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


def fold_many(seqs, args):
    """One batched RNAfold call; returns the dot-bracket string of each sequence."""
    inp = "".join(f">s{i}\n{s}\n" for i, s in enumerate(seqs))
    r = subprocess.run([args.rnafold, "--noPS", f"--jobs={args.jobs}"],
                       input=inp, capture_output=True, text=True)
    out = []
    for line in r.stdout.splitlines():
        line = line.strip()
        if line and line[0] in ".()":
            out.append(line.split()[0])
    return out


def pair_table(ss):
    """partner index of each position, -1 when unpaired"""
    par = [-1] * len(ss)
    st = []
    for i, c in enumerate(ss):
        if c in OPEN:
            st.append(i)
        elif c in CLOSE and st:
            j = st.pop()
            par[i] = j
            par[j] = i
    return par


def circ_dist(a, b, L):
    d = abs(a - b) % L
    return min(d, L - d)


def rod_ends(par, L):
    """(end1, end2, equator_sep/L, rodness) from the pair of greatest separation"""
    best, bi, bj = -1, -1, -1
    mids = []
    for i, j in enumerate(par):
        if j < 0 or j < i:
            continue
        d = circ_dist(i, j, L)
        mids.append(((i + j) / 2.0) % (L / 2.0))
        if d > best:
            best, bi, bj = d, i, j
    if bi < 0:
        return None
    c = (bi + bj) / 2.0
    e1, e2 = c % L, (c + L / 2.0) % L
    # spread of midpoints, on a circle of circumference L/2
    if mids:
        import math
        ang = [2 * math.pi * m / (L / 2.0) for m in mids]
        cs = sum(math.cos(a) for a in ang) / len(ang)
        sn = sum(math.sin(a) for a in ang) / len(ang)
        R = (cs * cs + sn * sn) ** 0.5
        rodness = (max(0.0, -2.0 * math.log(max(R, 1e-12)))) ** 0.5 / (2 * math.pi)
    else:
        rodness = 1.0
    return e1, e2, best / L, rodness


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    windows = defaultdict(list)
    for i, line in enumerate(open(args.manifest)):
        f = line.rstrip("\n").split("\t")
        if i == 0:
            h = {n: k for k, n in enumerate(f)}
            continue
        windows[f[h["cluster"]]].append(
            (f[h["model"]], int(f[h["col_lo"]]), int(f[h["col_hi"]])))
    print(f"{sum(len(v) for v in windows.values())} windows in "
          f"{len(windows)} clusters")

    fe = open(os.path.join(args.outdir, "end_dist.tsv"), "w")
    fs = open(os.path.join(args.outdir, "self_paired.tsv"), "w")
    fr = open(os.path.join(args.outdir, "rod_ends.tsv"), "w")
    print("model\tend_dist\trodness", file=fe)
    print("model\tself_paired\tn_seqs", file=fs)
    print("cluster\tacc\tlength\tend1\tend2\tequator_sep\trodness", file=fr)

    for ci, cn in enumerate(sorted(windows, key=lambda x: int(x)), 1):
        afa = os.path.join(args.clusters, f"cluster{cn}.afa")
        if not os.path.exists(afa):
            continue
        names, aln = read_fasta(afa)
        step = max(1, len(aln) // args.max_seqs)
        idx = list(range(0, len(aln), step))[:args.max_seqs]
        ung = ["".join(c for c in aln[i] if c not in GAPS) for i in idx]
        ss = fold_many(ung, args)
        if len(ss) != len(ung):
            print(f"  cluster {cn}: fold mismatch, skipped", file=sys.stderr)
            continue

        # column -> sequence position, per sampled sequence
        colmap, pars, ends, Ls = [], [], [], []
        for k, i in enumerate(idx):
            m, p = [], 0
            for c in aln[i]:
                if c in GAPS:
                    m.append(-1)
                else:
                    m.append(p)
                    p += 1
            colmap.append(m)
            par = pair_table(ss[k])
            pars.append(par)
            L = len(ung[k])
            Ls.append(L)
            e = rod_ends(par, L)
            ends.append(e)
            if e:
                print(f"{cn}\t{names[i]}\t{L}\t{e[0]:.1f}\t{e[1]:.1f}\t"
                      f"{e[2]:.4f}\t{e[3]:.4f}", file=fr)

        for model, lo, hi in windows[cn]:
            sp_vals, ed_vals, rod_vals = [], [], []
            for k in range(len(idx)):
                m, par, L = colmap[k], pars[k], Ls[k]
                pos = [m[c] for c in range(lo, min(hi + 1, len(m))) if m[c] >= 0]
                if len(pos) < 10:
                    continue
                inside = set(pos)
                paired = [q for q in pos if par[q] >= 0]
                if paired:
                    sp_vals.append(sum(1 for q in paired if par[q] in inside)
                                   / len(paired))
                e = ends[k]
                if e:
                    mid = pos[len(pos) // 2]
                    d = min(circ_dist(mid, e[0], L), circ_dist(mid, e[1], L))
                    ed_vals.append(d / (L / 4.0))   # 0 at an end, 1 at the equator
                    rod_vals.append(e[3])
            sp = sum(sp_vals) / len(sp_vals) if sp_vals else 0.0
            ed = sum(ed_vals) / len(ed_vals) if ed_vals else 0.0
            rd = sum(rod_vals) / len(rod_vals) if rod_vals else 1.0
            print(f"{model}\t{ed:.4f}\t{rd:.4f}", file=fe)
            print(f"{model}\t{sp:.4f}\t{len(sp_vals)}", file=fs)
        if ci % 20 == 0:
            print(f"  {ci}/{len(windows)} clusters")
    fe.close(); fs.close(); fr.close()
    print(f"wrote {args.outdir}/end_dist.tsv, self_paired.tsv, rod_ends.tsv")


if __name__ == "__main__":
    main()
