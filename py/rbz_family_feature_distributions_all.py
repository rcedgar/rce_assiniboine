#!/usr/bin/env python3
"""Per-family feature distributions, every decoy family shown separately.

The first version of this figure pooled all 11 decoy families into one column,
which hides that they do not behave alike: humancirc, the shortest decoy family
at median 280 nt, supplies about 60% of all false positives at a 5% cut on
either feature, while most decoy families supply 1 to 3%. The hard negatives
for both rodness and pct_bulge are short circles, and pooling made that
invisible.

One row per family, one column per feature. The pooled DECOY row is weighted
equally per family: each family's density is computed separately and the
densities are averaged, rather than concatenating the raw values. The two agree
here because every decoy family has exactly 100 members, but the averaged form
stays correct if that ever stops being true.

The bimodality coefficient used before is dropped. It was not measuring modes:
the pooled decoy column, eleven families stacked, scored the LOWEST BC in the
table while a visibly unimodal avsunviroid scored 0.82, because BC responds to
skew. In its place is dBIC from a two-component Gaussian mixture fitted by EM
against a single Gaussian. Positive dBIC favours two components.
"""

import argparse
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                    # noqa: E402
import numpy as np                                 # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_window_rod_geometry import pair_table, rod_ends      # noqa: E402
from dotbracket_circular_features import (                    # noqa: E402
    extract_circular_rna_features)

CUTS = [
    ("pct_bulge", 12.0),
    ("pct_symmetric_loops", 10.0),
    ("pct_excess_bulges", 8.0),
    ("bulge_to_stem_ratio", 0.175),
    ("bulge_length_L2_norm", 10.0),
    ("rodness", None),
]

C_VLE, C_DECOY, C_POOL, C_CUT = "#d55e00", "#0072b2", "#4a4a4a", "#444444"


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--folds", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--tsv", required=True)
    return p.parse_args()


def dbic(v):
    """BIC(1 Gaussian) - BIC(2 Gaussians, EM). Positive favours two modes."""
    x = np.asarray(v, dtype=float)
    n = len(x)
    if n < 20:
        return float("nan")
    sd = x.std()
    if sd == 0:
        return float("nan")
    ll1 = float(np.sum(-0.5 * np.log(2 * np.pi * sd ** 2)
                       - (x - x.mean()) ** 2 / (2 * sd ** 2)))
    bic1 = 2 * math.log(n) - 2 * ll1

    lo, hi = np.percentile(x, 25), np.percentile(x, 75)
    mu = np.array([lo, hi], dtype=float)
    if mu[0] == mu[1]:
        return float("nan")
    var = np.array([sd ** 2, sd ** 2], dtype=float)
    w = np.array([0.5, 0.5])
    for _ in range(300):
        var = np.maximum(var, 1e-12)
        p = np.stack([w[k] * np.exp(-(x - mu[k]) ** 2 / (2 * var[k]))
                      / np.sqrt(2 * np.pi * var[k]) for k in range(2)])
        tot = p.sum(axis=0)
        tot[tot <= 0] = 1e-300
        r = p / tot
        nk = r.sum(axis=1)
        if np.any(nk < 1e-6):
            return float("nan")
        w = nk / n
        mu = (r * x).sum(axis=1) / nk
        var = (r * (x - mu[:, None]) ** 2).sum(axis=1) / nk
    var = np.maximum(var, 1e-12)
    p = np.stack([w[k] * np.exp(-(x - mu[k]) ** 2 / (2 * var[k]))
                  / np.sqrt(2 * np.pi * var[k]) for k in range(2)])
    tot = p.sum(axis=0)
    tot[tot <= 0] = 1e-300
    ll2 = float(np.sum(np.log(tot)))
    bic2 = 5 * math.log(n) - 2 * ll2
    return bic1 - bic2


def main():
    args = parse_args()

    data, fam, cls, ln = {}, {}, {}, {}
    with open(args.folds) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            lab, seq, ss = f[0], f[1], f[2]
            e = rod_ends(pair_table(ss), len(ss))
            if not e:
                continue
            try:
                ft = extract_circular_rna_features(
                    ss, max_unpaired_gap=5, train_median_bulge_len=1.0,
                    sequence=seq)
            except Exception:
                continue
            row, ok = {}, True
            for name, _ in CUTS:
                if name == "rodness":
                    row[name] = e[3]
                elif name in ft:
                    row[name] = float(ft[name])
                else:
                    ok = False
            if not ok:
                continue
            data[lab] = row
            ln[lab] = len(ss)
            parts = lab.split("_")
            cls[lab] = parts[0]
            fam[lab] = parts[1] if len(parts) > 1 else "?"

    def members(f, c):
        return [k for k in data if fam[k] == f and cls[k] == c]

    vf = sorted({fam[k] for k in data if cls[k] == "VLE"},
                key=lambda f: -len(members(f, "VLE")))
    df = sorted({fam[k] for k in data if cls[k] == "DECOY"})
    rows = ([(f, "VLE") for f in vf] + [("DECOY pooled", "POOL")]
            + [(f, "DECOY") for f in df])
    print(f"{len(data):,} circles, {len(vf)} VLE families, "
          f"{len(df)} decoy families")

    fig, axes = plt.subplots(len(rows), len(CUTS),
                             figsize=(2.28 * len(CUTS), 1.12 * len(rows)),
                             squeeze=False)
    out = open(args.tsv, "w")
    print("feature\tclass\tfamily\tn\tmedian\tmedian_length\tdelta_bic\t"
          "frac_below_cut", file=out)

    for c, (name, cut) in enumerate(CUTS):
        allv = [data[k][name] for k in data]
        lo, hi = np.percentile(allv, 0.5), np.percentile(allv, 99.5)
        bins = np.linspace(lo, hi, 28)
        mids = 0.5 * (bins[1:] + bins[:-1])
        for r, (label, kind) in enumerate(rows):
            ax = axes[r][c]
            if kind == "POOL":
                # equal weight per decoy family: average the per-family densities
                dens = []
                for f in df:
                    v = [data[k][name] for k in members(f, "DECOY")]
                    h, _ = np.histogram(v, bins=bins, density=True)
                    dens.append(h)
                h = np.mean(dens, axis=0)
                ax.bar(mids, h, width=(bins[1] - bins[0]), color=C_POOL,
                       alpha=0.85, edgecolor="white", linewidth=0.3)
                vals = [data[k][name] for k in data if cls[k] == "DECOY"]
                lens = [ln[k] for k in data if cls[k] == "DECOY"]
                colr = C_POOL
            else:
                keys = members(label, kind)
                vals = [data[k][name] for k in keys]
                lens = [ln[k] for k in keys]
                colr = C_VLE if kind == "VLE" else C_DECOY
                ax.hist(vals, bins=bins, color=colr, alpha=0.85, density=True,
                        edgecolor="white", linewidth=0.3)

            db = dbic(vals)
            below = (sum(1 for x in vals if x < cut) / len(vals)
                     if (vals and cut is not None) else float("nan"))
            print(f"{name}\t{kind}\t{label}\t{len(vals)}\t{np.median(vals):.4g}\t"
                  f"{np.median(lens):.0f}\t{db:.1f}\t"
                  f"{'' if cut is None else f'{below:.3f}'}", file=out)

            if cut is not None and lo <= cut <= hi:
                ax.axvline(cut, color=C_CUT, linewidth=1.0, linestyle="--")
            ax.set_yticks([])
            ax.set_xlim(lo, hi)
            ax.tick_params(axis="x", labelsize=5.4, length=2)
            for s in ("top", "right", "left"):
                ax.spines[s].set_visible(False)
            ax.spines["bottom"].set_linewidth(0.5)
            txt = f"dBIC {db:.0f}" if db == db else "dBIC n/a"
            if cut is not None and below == below:
                txt += f"  cut {below:.0%}"
            ax.text(0.97, 0.88, txt, transform=ax.transAxes, ha="right",
                    va="top", fontsize=5.0, color="0.3")
            if r == 0:
                ax.set_title(name, fontsize=7.4, pad=5)
            if c == 0:
                ml = int(np.median(lens))
                ax.set_ylabel(f"{label}\nn={len(vals)}  {ml} nt",
                              fontsize=6.0, rotation=0, ha="right",
                              va="center", labelpad=34)
    out.close()

    fig.suptitle(
        "Per-family distributions, every decoy family separate. Orange VLE, "
        "blue decoy, grey the decoy pool weighted equally per family.\n"
        "Dashed line is the cut in filter_circle_features_VLE_outliers.py and "
        "'cut %' is the fraction of that family it removes. dBIC > 0 favours "
        "two modes.",
        fontsize=8.0, y=0.998)
    fig.tight_layout(rect=(0, 0, 1, 0.962))
    fig.savefig(args.out, dpi=190)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
