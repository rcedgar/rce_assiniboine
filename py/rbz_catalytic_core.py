#!/usr/bin/env python3
"""Invariant-but-unpaired columns: a signal for catalysis rather than structure.

Every feature tried so far measures STRUCTUREDNESS. structure asks whether a
family agrees on a fold, recurrence whether a window has relatives elsewhere,
the MFE Z-score whether a window folds better than its shuffles. A conserved
rod duplex satisfies all three, which is why the background is hard and why
recurrence turned out to be reading the database rather than the windows.

None of them asks what actually makes a ribozyme a ribozyme. A self-cleaving
ribozyme is a small set of near-invariant nucleotides held in a precise
arrangement, and those nucleotides are mostly NOT base-paired: the hammerhead
core CUGANGA and GAAA sits in junctions and loops, while the stems around it are
free to vary so long as they keep pairing. So the catalytic signature is
sequence invariance that base pairing does NOT explain.

In a rod the opposite holds. A column is conserved there BECAUSE its partner
constrains it, and the unpaired positions, bulges and loops, are the least
conserved part of the molecule. So the contrast

    mean conservation of unpaired columns - mean conservation of paired columns

should be strongly negative for rod background and near zero or positive for a
catalytic core. That contrast is the feature. It is intrinsic to one window's own
alignment, needs no relative in any other cluster, and so is not subject to the
database asymmetry that inflated recurrence, nor to the rare-family ceiling that
any abundance statistic has by construction.

This also explains, rather than merely coexisting with, the earlier negative
result that covariation does not work here. Covariation needs substitutions at
paired positions. A catalytic core has no substitutions to offer. Invariance is
not the absence of the signal, it IS the signal, and it is being measured on the
columns covariation necessarily ignores.

Pilot: a stratified sample of windows, capped per family so no family dominates,
scored against the three incumbent features on the same windows.
"""
import argparse, os, random, re, statistics, subprocess, sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rbz_rbzness as rz                                      # noqa: E402
from rbz_null_comparison import rescale                       # noqa: E402
from rbz_recurrence_strand import auc                         # noqa: E402

RNA = os.path.expanduser("~/miniconda3/envs/std/bin/RNAalifold")


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--grid", required=True)
    p.add_argument("--per-class", type=int, default=900)
    p.add_argument("--per-family", type=int, default=8)
    p.add_argument("--hi", type=float, default=0.9)
    p.add_argument("--scratch", default="/tmp/claude-1000/s/813319350404/scratchpad")
    p.add_argument("--out", required=True)
    return p.parse_args()


def read_window_alignments(grid, wanted):
    """clusterN.sto holds one Stockholm record per window, keyed by #=GF ID"""
    need = defaultdict(set)
    for m in wanted:
        # model names look like c12_w050_o0036, so the cluster number is the
        # digits after the leading c of the first field
        need[m.split("_")[0].lstrip("c")].add(m)
    got = {}
    for cn, models in need.items():
        path = os.path.join(grid, f"cluster{cn}.sto")
        if not os.path.exists(path):
            continue
        ident, rows = None, []
        for line in open(path):
            line = line.rstrip("\n")
            if line.startswith("#=GF ID"):
                ident = line.split()[-1]
            elif line.startswith("//"):
                if ident in models and rows:
                    got[ident] = rows
                ident, rows = None, []
            elif line and not line.startswith("#"):
                parts = line.split()
                if len(parts) == 2:
                    rows.append(parts[1].upper())
    return got


def fold_all(aln, scratch, tag):
    """one RNAalifold pass over a multi-record Stockholm, returning structures"""
    path = os.path.join(scratch, f"{tag}.sto")
    with open(path, "w") as fh:
        for m, rows in aln.items():
            print("# STOCKHOLM 1.0", file=fh)
            print(f"#=GF ID {m}\n", file=fh)
            for i, r in enumerate(rows):
                print(f"s{i:<14}{r}", file=fh)
            print("//", file=fh)
    out = subprocess.run([RNA, "--noPS", path], capture_output=True, text=True,
                         cwd=scratch)
    ss, name = {}, None
    for line in out.stdout.splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
        elif name and "=" in line and line.lstrip().startswith(("(", ".", "<")):
            ss[name] = line.split()[0]
            name = None
    os.unlink(path)
    return ss


def features(rows, ss):
    """conservation split by whether the consensus structure pairs the column"""
    n, L = len(rows), min(len(ss), min(len(r) for r in rows))
    cons = []
    for k in range(L):
        cnt = defaultdict(int)
        for r in rows:
            cnt[r[k]] += 1
        cons.append(max(cnt.values()) / n)
    pr = [k for k in range(L) if ss[k] in "()<>"]
    up = [k for k in range(L) if ss[k] not in "()<>"]
    if not pr or not up:
        return None
    cp, cu = statistics.mean(cons[k] for k in pr), statistics.mean(cons[k] for k in up)
    return {
        "contrast": cu - cp,
        "inv_unpaired": sum(1 for k in up if cons[k] >= 0.95) / L,
        "cons_unpaired": cu,
    }


def main():
    args = parse_args()
    obs = rescale(rz.load_grid(args.grid, "x"))
    rng = random.Random(17)

    def take(sel):
        byf = defaultdict(list)
        for v in sel:
            byf[v["cluster"]].append(v)
        pool = []
        for f, vs in byf.items():
            rng.shuffle(vs)
            pool += vs[:args.per_family]
        rng.shuffle(pool)
        return pool[:args.per_class]

    pos = take([v for v in obs if v["tp"] and v["frac"] >= args.hi])
    neg = take([v for v in obs if v["frac"] == 0.0])
    print(f"sampled {len(pos)} positive and {len(neg)} background windows, "
          f"max {args.per_family} per family")

    idx = {v["model"]: v for v in pos + neg}
    aln = read_window_alignments(args.grid, list(idx))
    print(f"recovered alignments for {len(aln)} of {len(idx)}")
    ss = fold_all(aln, args.scratch, "catcore")
    print(f"folded {len(ss)}")

    rows = []
    for m, a in aln.items():
        if m not in ss:
            continue
        f = features(a, ss[m])
        if f:
            f.update(label=idx[m]["tp"] and idx[m]["frac"] >= args.hi,
                     cluster=idx[m]["cluster"], model=m,
                     structure=idx[m]["structure"],
                     recurrence=idx[m]["recurrence"],
                     rbzness=idx[m]["rbzness"])
            rows.append(f)
    P = [r for r in rows if r["label"]]
    N = [r for r in rows if not r["label"]]
    print(f"scored {len(P)} positive, {len(N)} background\n")
    print(f"{'feature':<22}{'AUC':>8}   {'median pos':>11}{'median bg':>11}")
    order = [("contrast", "NEW unpaired - paired cons"),
             ("inv_unpaired", "NEW invariant unpaired"),
             ("cons_unpaired", "NEW cons of unpaired"),
             ("structure", "structure"), ("recurrence", "recurrence"),
             ("rbzness", "rbzness")]
    for k, lab in order:
        a = auc([r[k] for r in P], [r[k] for r in N])
        print(f"{lab:<22}{a:>8.4f}   "
              f"{statistics.median(r[k] for r in P):>11.3f}"
              f"{statistics.median(r[k] for r in N):>11.3f}")
    with open(args.out, "w") as fh:
        ks = [k for k, _ in order]
        print("model\tcluster\tlabel\t" + "\t".join(ks), file=fh)
        for r in rows:
            print(f"{r['model']}\t{r['cluster']}\t{int(r['label'])}\t"
                  + "\t".join(f"{r[k]:.5f}" for k in ks), file=fh)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
