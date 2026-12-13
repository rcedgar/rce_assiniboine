#!/usr/bin/env python3
"""Does rodness add anything to pct_bulge as a VLE predictor?

pct_bulge separates VLE from DECOY at oriented AUC 0.986 with Cohen's d 4.19,
the largest effect in analyze_circle_features, and the earlier finding was that
no other feature added useful information.

rodness is topology-specific: it measures how closely a circle's base pairs all
share one midpoint, which is the definition of a rod. So it should do well on
pospiviroids and badly on the VLEs that are not rods, avsunviroids and obelisks,
whereas pct_bulge counts imperfect duplex regardless of global topology and
should hold up across all of them.

That matters beyond feature choice. A candidate set selected on rodness would be
biased toward the rod-like subset of VLEs, and the ribozyme enrichment measured
through it would be a biased estimate. Per-VLE-family AUC against the pooled
decoys is the direct test.
"""

import argparse
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_window_rod_geometry import pair_table, rod_ends      # noqa: E402
# The committed feature TSV is headerless and predates the current feature set:
# extract_circular_rna_features now returns 40 features where that table has 24.
# Its columns were sorted(keys()) at the time, so the 24 names in
# feature_ranking.tsv, sorted, recover the column order exactly. Deriving it from
# that file rather than hardcoding keeps the two in step if either is regenerated.
def _names(ranking):
    with open(ranking) as fh:
        next(fh)
        return sorted(line.split("\t")[0] for line in fh if line.strip())


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--folds", required=True)
    p.add_argument("--features", required=True)
    p.add_argument("--ranking", required=True,
                   help="feature_ranking.tsv, for the column order")
    p.add_argument("--out", required=True)
    return p.parse_args()


def auc(pos, neg):
    """Tie-aware Mann-Whitney AUC, P(pos > neg) + 0.5 P(tie)."""
    if not pos or not neg:
        return float("nan")
    allv = sorted(pos + neg)
    rank, i = {}, 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1] == allv[i]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        rank[allv[i]] = r
        i = j + 1
    s = sum(rank[v] for v in pos)
    n1, n2 = len(pos), len(neg)
    return (s - n1 * (n1 + 1) / 2.0) / (n1 * n2)


def main():
    args = parse_args()

    rod, fam = {}, {}
    with open(args.folds) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            lab, ss = f[0], f[2]
            e = rod_ends(pair_table(ss), len(ss))
            if e:
                rod[lab] = e[3]
                fam[lab] = lab.split("_")[1] if "_" in lab else "?"

    bulge, length, cls = {}, {}, {}
    names = _names(args.ranking)
    i_bulge, i_len = names.index("pct_bulge"), names.index("nr_bases")
    with open(args.features) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 1 + len(names):
                continue
            lab = f[0]
            try:
                bulge[lab] = float(f[1 + i_bulge])
                length[lab] = float(f[1 + i_len])
            except ValueError:
                continue
            cls[lab] = lab.split("_")[0]

    common = [k for k in cls if k in rod]
    vle = [k for k in common if cls[k] == "VLE"]
    dec = [k for k in common if cls[k] == "DECOY"]
    print(f"{len(common)} circles with both rodness and features: "
          f"{len(vle)} VLE, {len(dec)} DECOY\n")

    # rodness is LOW for VLE, so orient it as -rodness
    r_v = [-rod[k] for k in vle]
    r_d = [-rod[k] for k in dec]
    b_v = [bulge[k] for k in vle]
    b_d = [bulge[k] for k in dec]
    print("overall, VLE vs DECOY (oriented so higher = more VLE-like)")
    print(f"  rodness    AUC {auc(r_v, r_d):.4f}")
    print(f"  pct_bulge  AUC {auc(b_v, b_d):.4f}\n")

    print("per VLE family, against ALL pooled decoys")
    print(f"{'family':>14}{'n':>5}{'rodness AUC':>14}{'pct_bulge AUC':>15}"
          f"{'med rodness':>13}{'med bulge':>11}")
    fams = sorted({fam[k] for k in vle})
    rows = []
    for fm in fams:
        g = [k for k in vle if fam[k] == fm]
        if len(g) < 5:
            continue
        ar = auc([-rod[k] for k in g], r_d)
        ab = auc([bulge[k] for k in g], b_d)
        rows.append((fm, len(g), ar, ab,
                     statistics.median([rod[k] for k in g]),
                     statistics.median([bulge[k] for k in g])))
        print(f"{fm:>14}{len(g):>5}{ar:>14.4f}{ab:>15.4f}"
              f"{rows[-1][4]:>13.3f}{rows[-1][5]:>11.1f}")
    print(f"{'DECOY (ref)':>14}{len(dec):>5}{'':>14}{'':>15}"
          f"{statistics.median([rod[k] for k in dec]):>13.3f}"
          f"{statistics.median([bulge[k] for k in dec]):>11.1f}")

    with open(args.out, "w") as fh:
        print("family\tn\trodness_auc\tpct_bulge_auc\tmedian_rodness\t"
              "median_pct_bulge", file=fh)
        for fm, n, ar, ab, mr, mb in rows:
            print(f"{fm}\t{n}\t{ar:.4f}\t{ab:.4f}\t{mr:.4f}\t{mb:.2f}", file=fh)

    # does rodness add to pct_bulge? AUC of the best 2-feature combination,
    # scanning the weight, with each feature z-scored on the pooled data.
    def z(vals):
        m = statistics.median(vals)
        sd = statistics.pstdev(vals) or 1.0
        return m, sd
    mb_, sb_ = z(b_v + b_d)
    mr_, sr_ = z(r_v + r_d)
    print("\ncombination, score = w*bulge_z + (1-w)*(-rodness)_z")
    best = None
    for i in range(11):
        w = i / 10.0
        sv = [w * (b - mb_) / sb_ + (1 - w) * (r - mr_) / sr_
              for b, r in zip(b_v, r_v)]
        sd_ = [w * (b - mb_) / sb_ + (1 - w) * (r - mr_) / sr_
               for b, r in zip(b_d, r_d)]
        a = auc(sv, sd_)
        if w in (0.0, 0.5, 1.0):
            print(f"  w={w:.1f}  AUC {a:.4f}")
        if best is None or a > best[1]:
            best = (w, a)
    print(f"  best w={best[0]:.1f}  AUC {best[1]:.4f}")


if __name__ == "__main__":
    main()
