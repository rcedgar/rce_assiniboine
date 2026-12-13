#!/usr/bin/env python3
"""rodness vs pct_bulge across ALL VLE families, avsunviroid included.

The committed comparison cannot answer the question it is being asked. Its
feature table is controls_folds_100_per_family_circle_features_VLE_excludes_
discarded.tsv, and the discarded set is all 100 avsunviroids: the 375 VLEs in it
are ambivirus 93, obelisk 89, pospiviroid 93, ribozyvirus 95 and zetavirus 5. So
the earlier finding that pct_bulge predicts VLEness at AUC 0.986 was measured
with the branched family removed, which is exactly the family a rod-shaped
prior is expected to miss.

This recomputes both features from the folds for every family. pct_bulge comes
from the current extract_circular_rna_features, which now returns 40 features
where the committed table has 24, so it is validated against the committed
column on the 1,475 circles they share before being trusted on the rest.
"""

import argparse
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_window_rod_geometry import pair_table, rod_ends      # noqa: E402
from dotbracket_circular_features import (                    # noqa: E402
    extract_circular_rna_features)
from rbz_rodness_vs_bulge import auc, _names                  # noqa: E402


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--folds", required=True)
    p.add_argument("--features", required=True)
    p.add_argument("--ranking", required=True)
    p.add_argument("--out", required=True)
    return p.parse_args()


def main():
    args = parse_args()

    rod, bulge, fam, cls = {}, {}, {}, {}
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
                feats = extract_circular_rna_features(
                    ss, max_unpaired_gap=5, train_median_bulge_len=1.0,
                    sequence=seq)
            except Exception:
                continue
            if "pct_bulge" not in feats:
                continue
            rod[lab] = e[3]
            bulge[lab] = float(feats["pct_bulge"])
            parts = lab.split("_")
            cls[lab] = parts[0]
            fam[lab] = parts[1] if len(parts) > 1 else "?"

    # validate the recomputed pct_bulge against the committed column
    names = _names(args.ranking)
    i_b = names.index("pct_bulge")
    old, n_cmp, n_close = {}, 0, 0
    with open(args.features) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 1 + len(names):
                continue
            try:
                old[f[0]] = float(f[1 + i_b])
            except ValueError:
                pass
    diffs = []
    for k, v in old.items():
        if k in bulge:
            n_cmp += 1
            d = abs(v - bulge[k])
            diffs.append(d)
            if d <= max(0.05, 0.01 * abs(v)):
                n_close += 1
    print(f"pct_bulge validation on {n_cmp:,} shared circles: "
          f"{n_close:,} agree, median |diff| "
          f"{statistics.median(diffs) if diffs else float('nan'):.4f}")
    if n_cmp and n_close / n_cmp < 0.95:
        print("  WARNING: the recomputed pct_bulge does not reproduce the "
              "committed column, so cross-family comparison below is unsafe")
    print()

    vle = [k for k in cls if cls[k] == "VLE"]
    dec = [k for k in cls if cls[k] == "DECOY"]
    r_d = [-rod[k] for k in dec]
    b_d = [bulge[k] for k in dec]
    print(f"{len(vle)} VLE, {len(dec)} DECOY (all families, nothing discarded)")
    print(f"  rodness    AUC {auc([-rod[k] for k in vle], r_d):.4f}")
    print(f"  pct_bulge  AUC {auc([bulge[k] for k in vle], b_d):.4f}\n")

    print("per VLE family, against ALL pooled decoys")
    print(f"{'family':>14}{'n':>5}{'rodness AUC':>13}{'bulge AUC':>11}"
          f"{'med rodness':>13}{'med bulge':>11}")
    rows = []
    for fm in sorted({fam[k] for k in vle}):
        g = [k for k in vle if fam[k] == fm]
        if len(g) < 5:
            continue
        ar = auc([-rod[k] for k in g], r_d)
        ab = auc([bulge[k] for k in g], b_d)
        mr = statistics.median([rod[k] for k in g])
        mb = statistics.median([bulge[k] for k in g])
        rows.append((fm, len(g), ar, ab, mr, mb))
        print(f"{fm:>14}{len(g):>5}{ar:>13.4f}{ab:>11.4f}{mr:>13.3f}{mb:>11.1f}")
    print(f"{'DECOY (ref)':>14}{len(dec):>5}{'':>13}{'':>11}"
          f"{statistics.median([rod[k] for k in dec]):>13.3f}"
          f"{statistics.median([bulge[k] for k in dec]):>11.1f}")

    with open(args.out, "w") as fh:
        print("family\tn\trodness_auc\tpct_bulge_auc\tmedian_rodness\t"
              "median_pct_bulge", file=fh)
        for fm, n, ar, ab, mr, mb in rows:
            print(f"{fm}\t{n}\t{ar:.4f}\t{ab:.4f}\t{mr:.4f}\t{mb:.2f}", file=fh)

    # worst-family performance is what a screen actually lives on
    print("\nworst VLE family for each feature (the screen's real sensitivity)")
    wr = min(rows, key=lambda r: r[2])
    wb = min(rows, key=lambda r: r[3])
    print(f"  rodness    worst {wr[0]} AUC {wr[2]:.4f}")
    print(f"  pct_bulge  worst {wb[0]} AUC {wb[3]:.4f}")

    mb_ = statistics.median(b_d + [bulge[k] for k in vle])
    sb_ = statistics.pstdev(b_d + [bulge[k] for k in vle]) or 1.0
    mr_ = statistics.median(r_d + [-rod[k] for k in vle])
    sr_ = statistics.pstdev(r_d + [-rod[k] for k in vle]) or 1.0
    print("\ncombination, score = w*bulge_z + (1-w)*(-rodness)_z")
    best = None
    for i in range(11):
        w = i / 10.0
        sv = [w * (bulge[k] - mb_) / sb_ + (1 - w) * (-rod[k] - mr_) / sr_
              for k in vle]
        sdv = [w * (bulge[k] - mb_) / sb_ + (1 - w) * (-rod[k] - mr_) / sr_
               for k in dec]
        a = auc(sv, sdv)
        if w in (0.0, 0.5, 1.0):
            print(f"  w={w:.1f}  AUC {a:.4f}")
        if best is None or a > best[1]:
            best = (w, a)
    print(f"  best w={best[0]:.1f}  AUC {best[1]:.4f}")


if __name__ == "__main__":
    main()
