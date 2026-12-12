#!/usr/bin/env python3
"""Modified z-scores for dez windows, scaled against the ROD background.

Why not a p-value. A p-value needs a null, and a true null here would require
knowing that a background cluster has no ribozyme. That is unverifiable: absence
of a CM hit is not absence of a ribozyme. The background is a mixture, 4.3% of
its clusters contaminated by detectable ribozymes and an unknown fraction by
undetectable ones. So no p-values are computed and no Benjamini-Hochberg step is
taken: a q-value asserts a false discovery rate, and an FDR claim needs the
mixture proportion, which is exactly what we do not have.

What is computed instead. The background supplies a SCALE, which was always its
real value: it makes windows comparable across the five widths and removes the
rod confound with coefficients fitted off-data. Per window width, on background
windows only:

    resid  = statistic - (a + b*self_paired + c*end_dist)
    mod_z  = (resid - median(resid_bg)) / (1.4826 * MAD(resid_bg))

1.4826 puts the MAD on the same footing as a standard deviation for a normal,
but nothing here assumes normality and mod_z is not converted to a probability.
Both statistics are negated first, so more negative is better, and the two
mod_z values are averaged.

The bg% column is descriptive, not an error rate: the percentage of background
windows passing the same cutoff, and the number of dez windows that implies if
dez looked like the background. It includes the contamination, so it overstates
how many are truly background-like.

Evidence is the measured recovery and FP against the CM answer key, which is
observed rather than modelled. Two background variants are reported, with the
contaminated clusters kept and dropped; their difference bounds the known-family
part of the mixture effect. The unknown part stays unmeasured.
"""

import argparse
import csv
import glob
import os
import statistics
from collections import defaultdict

RARE = {"new_vs5", "hairpin-meta", "twister-P1"}
WIDTHS = (50, 75, 100, 150, 200)


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--background", default="dez_rbz_background_null")
    p.add_argument("--cuts", default="-1.0,-1.5,-2.0,-2.5,-3.0,-4.0")
    p.add_argument("--k", type=int, default=4, help="top-k baseline")
    p.add_argument("--merge-gap", type=int, default=15)
    p.add_argument("--out", default="dez_window_grid/background_modz.tsv")
    return p.parse_args()


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_grid(d):
    need = ["manifest.tsv", "alifold_plus.tsv", "windows.tsv",
            "self_paired.tsv", "end_dist.tsv"]
    if any(not os.path.exists(os.path.join(d, n)) for n in need):
        return None
    man = {r["model"]: r for r in read_tsv(f"{d}/manifest.tsv")}
    ali = {r["model"]: r for r in read_tsv(f"{d}/alifold_plus.tsv")}
    win = {r["model"]: r for r in read_tsv(f"{d}/windows.tsv")}
    sp = {r["model"]: float(r["self_paired"])
          for r in read_tsv(f"{d}/self_paired.tsv")}
    ed = {r["model"]: float(r["end_dist"])
          for r in read_tsv(f"{d}/end_dist.tsv")}
    out = {}
    for m in ali:
        if m in man and m in win and m in sp and m in ed:
            try:
                out[m] = dict(cluster=man[m]["cluster"],
                              width=int(man[m]["window"]),
                              col_lo=int(man[m]["col_lo"]),
                              col_hi=int(man[m]["col_hi"]),
                              npairs=-float(ali[m]["n_pairs"]),
                              cross=-float(win[m]["outlier"]),
                              sp=sp[m], ed=ed[m])
            except (ValueError, KeyError):
                continue
    return out


def fit(y, X):
    """least squares coefficients, Gauss-Jordan on the normal equations"""
    k = len(X[0])
    A = [[sum(X[i][a] * X[i][c] for i in range(len(X))) for c in range(k)]
         for a in range(k)]
    v = [sum(X[i][a] * y[i] for i in range(len(X))) for a in range(k)]
    for c in range(k):
        p = max(range(c, k), key=lambda r: abs(A[r][c]))
        A[c], A[p] = A[p], A[c]
        v[c], v[p] = v[p], v[c]
        if abs(A[c][c]) < 1e-12:
            return [0.0] * k
        for r in range(k):
            if r != c:
                f = A[r][c] / A[c][c]
                for cc in range(c, k):
                    A[r][cc] -= f * A[c][cc]
                v[r] -= f * v[c]
    return [v[c] / A[c][c] for c in range(k)]


def main():
    args = parse_args()
    dez = load_grid(args.grid)
    if dez is None:
        raise SystemExit(f"no complete grid in {args.grid}")
    loci = read_tsv(f"{args.grid}/rbz_loci.tsv")
    byc_loci = defaultdict(list)
    for l in loci:
        byc_loci[l["cluster"]].append(l)
    n_loci = len(loci)
    n_rare = sum(1 for l in loci
                 if (l["cms"].split(",")[0] if l["cms"] else "") in RARE)

    bg, reps = {}, []
    for d in sorted(glob.glob(f"{args.background}/rep*/grid")):
        g = load_grid(d)
        if not g:
            continue
        rep = d.split("/")[-2]
        reps.append(rep)
        dirty = set()
        rtsv = f"{args.background}/{rep}/ribozymes.tsv"
        if os.path.exists(rtsv):
            for r in read_tsv(rtsv):
                dirty.add(r["cluster"])
        for m, v in g.items():
            v["dirty"] = v["cluster"] in dirty
            bg[f"{rep}:{m}"] = v
    if not bg:
        raise SystemExit(f"no background grids under {args.background}")

    print(f"dez:        {len(dez)} windows, "
          f"{len({v['cluster'] for v in dez.values()})} clusters, "
          f"{n_loci} loci ({n_rare} rare)")
    print(f"background: {len(bg)} windows over {len(reps)} replicates "
          f"({sum(1 for v in bg.values() if v['dirty'])} in contaminated "
          f"clusters)")

    def merge(iv):
        out = []
        for lo, hi in sorted(iv):
            if out and lo - out[-1][1] - 1 <= args.merge_gap:
                out[-1][1] = max(out[-1][1], hi)
            else:
                out.append([lo, hi])
        return out

    # total columns available per cluster, so coverage can be reported: recall
    # is meaningless without it, because a wider interval covers a locus by
    # luck. This is the same trap the boundary-refinement work ran into.
    span_tot = defaultdict(int)
    for v in dez.values():
        span_tot[v["cluster"]] = max(span_tot[v["cluster"]], v["col_hi"] + 1)
    all_cols = sum(span_tot.values())

    def evaluate(sel):
        cols = defaultdict(set)
        byc = defaultdict(list)
        for m in sel:
            byc[dez[m]["cluster"]].append(m)
        tp = fp = npred = 0
        widths = []
        for cn, ms in byc.items():
            for lo, hi in merge([(dez[m]["col_lo"], dez[m]["col_hi"])
                                 for m in ms]):
                npred += 1
                widths.append(hi - lo + 1)
                cols[cn].update(range(lo, hi + 1))
                if any(min(hi, int(l["col_hi"])) - max(lo, int(l["col_lo"])) + 1 > 0
                       for l in byc_loci[cn]):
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
        cov = sum(len(v) for v in cols.values()) / max(1, all_cols)
        return (npred, len(byc), found / n_loci, rare / max(1, n_rare),
                fp / max(1, tp + fp), len(sel),
                statistics.median(widths) if widths else 0, cov)

    rows = []
    for drop_dirty, label in ((False, "all background windows"),
                              (True, "background minus contaminated clusters")):
        pool = [v for v in bg.values() if not (drop_dirty and v["dirty"])]
        coef, cen = {}, {}
        for W in WIDTHS:
            bw = [v for v in pool if v["width"] == W]
            if len(bw) < 200:
                continue
            for key in ("npairs", "cross"):
                co = fit([v[key] for v in bw],
                         [[1.0, v["sp"], v["ed"]] for v in bw])
                res = [v[key] - (co[0] + co[1] * v["sp"] + co[2] * v["ed"])
                       for v in bw]
                med = statistics.median(res)
                mad = statistics.median([abs(x - med) for x in res])
                coef[(W, key)] = co
                cen[(W, key)] = (med, 1.4826 * mad if mad > 0 else 1e-9)

        def modz(v):
            W = v["width"]
            tot = 0.0
            for key in ("npairs", "cross"):
                if (W, key) not in coef:
                    return None
                a, b, c = coef[(W, key)]
                med, sd = cen[(W, key)]
                tot += ((v[key] - (a + b * v["sp"] + c * v["ed"])) - med) / sd
            return tot / 2.0

        dz = {m: z for m, v in dez.items() if (z := modz(v)) is not None}
        bz = sorted(z for v in pool if (z := modz(v)) is not None)

        print(f"\nnull = {label}")
        print(f"{'cutoff':<14}{'wins':>7}{'preds':>7}{'medw':>6}{'cov%':>7}"
              f"{'recall':>8}{'rare':>7}{'FP%':>7}{'bg%':>7}")
        for cut in [float(x) for x in args.cuts.split(",")]:
            sel = [m for m, z in dz.items() if z <= cut]
            n, nc, rc, rr, fp, nw, mw, cov = evaluate(sel)
            nb = sum(1 for z in bz if z <= cut)
            bgp = 100.0 * nb / max(1, len(bz))
            print(f"{'mod_z <= ' + f'{cut:g}':<14}{nw:>7}{n:>7}{mw:>6.0f}"
                  f"{100 * cov:>7.1f}{rc:>8.3f}{rr:>7.3f}{100 * fp:>7.1f}"
                  f"{bgp:>7.2f}")
            rows.append((label, f"mod_z<={cut:g}", n, nc, rc, rr, fp, bgp))
        byc = defaultdict(list)
        for m in dz:
            byc[dez[m]["cluster"]].append(m)
        sel = [m for cn in byc
               for m in sorted(byc[cn], key=lambda x: dz[x])[:args.k]]
        n, nc, rc, rr, fp, nw, mw, cov = evaluate(sel)
        print(f"{'top ' + str(args.k) + '/cluster':<14}{nw:>7}{n:>7}{mw:>6.0f}"
              f"{100 * cov:>7.1f}{rc:>8.3f}{rr:>7.3f}{100 * fp:>7.1f}{'-':>7}")
        rows.append((label, f"top{args.k}", n, nc, rc, rr, fp, float("nan")))

        # Per-cluster allocation with a budget set by the score rather than
        # fixed. A global cutoff starves the clusters holding rare families,
        # because it spends everything where scores run high; a fixed k cannot
        # say "this cluster has five" or "this one has none". Clamping the count
        # of windows under a cutoff keeps the allocation per cluster while
        # letting the data choose the number.
        for cut, lo, hi in ((-2.0, 1, 8), (-2.5, 1, 6), (-3.0, 1, 8),
                            (-2.5, 2, 6)):
            sel = []
            for cn, ms in byc.items():
                ranked = sorted(ms, key=lambda x: dz[x])
                k = sum(1 for m in ranked if dz[m] <= cut)
                k = max(lo, min(hi, k))
                sel += ranked[:k]
            n, nc, rc, rr, fp, nw, mw, cov = evaluate(sel)
            lab2 = f"z<={cut:g} k{lo}-{hi}"
            print(f"{lab2:<14}{nw:>7}{n:>7}{mw:>6.0f}{100 * cov:>7.1f}"
                  f"{rc:>8.3f}{rr:>7.3f}{100 * fp:>7.1f}{'-':>7}")
            rows.append((label, lab2, n, nc, rc, rr, fp, float("nan")))

    with open(args.out, "w") as fh:
        print("background\trule\tpredictions\tclusters\trecall\trare_recall"
              "\tfpr\tbg_pct", file=fh)
        for lab, rule, n, nc, rc, rr, fp, bgp in rows:
            print(f"{lab}\t{rule}\t{n}\t{nc}\t{rc:.4f}\t{rr:.4f}\t{fp:.4f}"
                  f"\t{bgp:.3f}", file=fh)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
