#!/usr/bin/env python3
"""Per-family distributions of the VLE filter features, with the cuts drawn in.

filter_circle_features_VLE_outliers.py removes VLEs whose bulge features fall
below fixed thresholds, intending to drop genome fragments, which fold
anomalously. Two things were never checked. The thresholds are one-sided in the
same direction as the signal, so they discard VLEs that look decoy-like on
exactly the features being ranked; and avsunviroids are dropped by name before
any feature is read, so the family is absent rather than filtered.

A fragment population should show as a second peak, separate from the family's
main peak. A family that is simply low on a feature shows one peak in the wrong
place. Only the first justifies a cut, and only a per-family plot distinguishes
them, which is what this draws: one row per feature, one column per family, the
filter's threshold as a vertical line, and a bimodality coefficient per panel.

BC = (skew^2 + 1) / (kurtosis + 3(n-1)^2/((n-2)(n-3))). Above about 0.555
suggests two modes; a uniform distribution gives 0.555 exactly.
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

# feature -> the filter's cut, None where the filter does not cut on it
CUTS = [
    ("pct_bulge", 12.0),
    ("pct_symmetric_loops", 10.0),
    ("pct_excess_bulges", 8.0),
    ("bulge_to_stem_ratio", 0.175),
    ("bulge_length_L2_norm", 10.0),
    ("rodness", None),
]

# Okabe-Ito, as already used by analyze_circle_features.py
C_VLE, C_DECOY, C_CUT = "#d55e00", "#0072b2", "#444444"


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--folds", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--tsv", required=True)
    return p.parse_args()


def bimodality(v):
    v = np.asarray(v, dtype=float)
    n = len(v)
    if n < 8:
        return float("nan")
    sd = v.std(ddof=1)
    if sd == 0:
        return float("nan")
    z = (v - v.mean()) / sd
    skew = float((z ** 3).mean())
    kurt = float((z ** 4).mean()) - 3.0
    denom = kurt + 3.0 * (n - 1) ** 2 / ((n - 2) * (n - 3))
    if denom <= 0:
        return float("nan")
    return (skew ** 2 + 1.0) / denom


def main():
    args = parse_args()

    data, fam, cls = {}, {}, {}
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
            row = {}
            ok = True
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
            parts = lab.split("_")
            cls[lab] = parts[0]
            fam[lab] = parts[1] if len(parts) > 1 else "?"

    vfams = sorted({fam[k] for k in data if cls[k] == "VLE"
                    and sum(1 for j in data if fam[j] == fam[k]) >= 8})
    dec = [k for k in data if cls[k] == "DECOY"]
    cols = vfams + ["DECOY (all)"]
    print(f"{len(data):,} circles, {len(vfams)} VLE families, "
          f"{len(dec):,} decoys")

    fig, axes = plt.subplots(len(CUTS), len(cols),
                             figsize=(2.05 * len(cols), 1.62 * len(CUTS)),
                             squeeze=False)
    out = open(args.tsv, "w")
    print("feature\tfamily\tn\tmedian\tbimodality_coef\tfrac_below_cut",
          file=out)

    for r, (name, cut) in enumerate(CUTS):
        allv = [data[k][name] for k in data]
        lo, hi = np.percentile(allv, 0.5), np.percentile(allv, 99.5)
        bins = np.linspace(lo, hi, 26)
        for c, col in enumerate(cols):
            ax = axes[r][c]
            keys = dec if col.startswith("DECOY") else \
                [k for k in data if fam[k] == col and cls[k] == "VLE"]
            v = [data[k][name] for k in keys]
            colr = C_DECOY if col.startswith("DECOY") else C_VLE
            ax.hist(v, bins=bins, color=colr, alpha=0.85, density=True,
                    edgecolor="white", linewidth=0.35)
            bc = bimodality(v)
            below = (sum(1 for x in v if cut is not None and x < cut)
                     / len(v)) if (v and cut is not None) else float("nan")
            print(f"{name}\t{col}\t{len(v)}\t{np.median(v):.4g}\t"
                  f"{bc:.3f}\t{'' if cut is None else f'{below:.3f}'}",
                  file=out)
            if cut is not None and lo <= cut <= hi:
                ax.axvline(cut, color=C_CUT, linewidth=1.2, linestyle="--")
            ax.set_yticks([])
            ax.tick_params(axis="x", labelsize=6, length=2)
            for s in ("top", "right", "left"):
                ax.spines[s].set_visible(False)
            ax.spines["bottom"].set_linewidth(0.6)
            txt = f"BC {bc:.2f}" if bc == bc else "BC n/a"
            if cut is not None and below == below:
                txt += f"\ncut {below:.0%}"
            ax.text(0.97, 0.93, txt, transform=ax.transAxes, ha="right",
                    va="top", fontsize=5.6, color="0.25", linespacing=1.25)
            if r == 0:
                ax.set_title(col.replace("DECOY (all)", "DECOY\n(all 11)"),
                             fontsize=7.2, pad=4)
            if c == 0:
                ax.set_ylabel(name, fontsize=6.8)
    out.close()

    fig.suptitle(
        "Per-family distributions of the VLE filter features. Dashed line is "
        "the cut in filter_circle_features_VLE_outliers.py;\n'cut %' is the "
        "fraction of that family it removes. BC > 0.555 suggests two modes, "
        "which is what a fragment population would look like.",
        fontsize=7.6, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.945))
    fig.savefig(args.out, dpi=200)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
