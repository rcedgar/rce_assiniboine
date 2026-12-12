#!/usr/bin/env python3
"""Does the unwound MFE Z-score find the families the cross-cluster test cannot?

The cross-cluster statistic reached 81% of hammerhead loci and 0-17% of the rest,
structurally, because it asks whether a window has relatives elsewhere and a
family confined to one or two clusters has none. The MFE Z-score is intrinsic to
a single window, so it has no such limit. The question this answers is whether it
actually discriminates, and specifically whether it discriminates on the 25
rare-family loci.

Reported per family throughout. Pooled numbers on this dataset are misleading
because hammerhead is in 120 of 129 clusters, so anything that works on
hammerhead looks good overall.

    python3 rbz_mfe_zscore_score.py --zscores mfe_zscore.tsv \\
        --loci rbz_loci.tsv --clusters DIR
"""

import argparse
import os
import statistics
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--zscores", required=True)
    p.add_argument("--manifest", required=True,
                   help="for each window's alignment column range")
    p.add_argument("--loci", required=True)
    p.add_argument("--clusters", required=True)
    p.add_argument("--min-found", type=float, default=0.5)
    p.add_argument("--merge-gap", type=int, default=15)
    return p.parse_args()


def read_tsv(path):
    rows, header = [], None
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if header is None:
            header = f
            continue
        rows.append(dict(zip(header, f)))
    return rows


def merge(intervals, gap):
    out = []
    for lo, hi in sorted(intervals):
        if out and lo - out[-1][1] - 1 <= gap:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return out


def main():
    args = parse_args()
    Z = read_tsv(args.zscores)
    L = read_tsv(args.loci)

    # the z-score table does not carry column ranges, so join on the model name
    cols = {m["model"]: (m["col_lo"], m["col_hi"])
            for m in read_tsv(args.manifest)}
    missing = 0
    for z in Z:
        if z["model"] in cols:
            z["col_lo"], z["col_hi"] = cols[z["model"]]
        else:
            missing += 1
    Z = [z for z in Z if "col_lo" in z]
    if missing:
        print(f"warning: {missing} windows not found in the manifest, dropped")

    alen = {}
    for fn in os.listdir(args.clusters):
        if not fn.endswith(".afa"):
            continue
        n, started = 0, False
        for line in open(os.path.join(args.clusters, fn)):
            if line.startswith(">"):
                if started:
                    break
                started = True
                continue
            n += len(line.strip())
        alen[fn[7:-4]] = n

    print(f"{len(Z)} windows with a Z-score")

    # 1. does Z separate on-target from off-target windows, per family?
    print("\n=== mean z_best by family of the covered ribozyme")
    groups = defaultdict(list)
    off = []
    for z in Z:
        zb = float(z["z_best"])
        if z["on_target"] == "yes":
            fam = z["cms"].split(",")[0] if z["cms"] else "none"
            groups[fam].append(zb)
        else:
            off.append(zb)
    print(f"{'family':<22}{'windows':>8}{'mean z':>9}{'median':>9}"
          f"{'frac z<-3':>11}")
    for fam, v in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        print(f"{fam:<22}{len(v):>8}{statistics.fmean(v):>9.2f}"
              f"{statistics.median(v):>9.2f}"
              f"{sum(1 for x in v if x < -3) / len(v):>11.2f}")
    print(f"{'(off target)':<22}{len(off):>8}{statistics.fmean(off):>9.2f}"
          f"{statistics.median(off):>9.2f}"
          f"{sum(1 for x in off if x < -3) / len(off):>11.2f}")

    # 2. per locus: the best Z of any window covering it, by family
    bycl = defaultdict(list)
    for z in Z:
        bycl[z["cluster"]].append(z)
    per_fam = defaultdict(list)
    locus_best = []
    for l in L:
        lo, hi = int(l["col_lo"]), int(l["col_hi"])
        span = hi - lo + 1
        best = 1e9
        for z in bycl[l["cluster"]]:
            a, b = int(z["col_lo"]), int(z["col_hi"])
            if min(b, hi) - max(a, lo) + 1 >= 0.5 * span:
                best = min(best, float(z["z_best"]))
        if best < 1e8:
            fam = l["cms"].split(",")[0] if l["cms"] else "none"
            per_fam[fam].append(best)
            locus_best.append((best, l["locus"], fam, span))

    print("\n=== per locus, best z_best of any window covering it")
    print(f"{'family':<22}{'loci':>6}{'mean':>8}{'median':>8}"
          f"{'z<-3':>7}{'z<-4':>7}{'z<-5':>7}")
    for fam, v in sorted(per_fam.items(), key=lambda kv: -len(kv[1])):
        print(f"{fam:<22}{len(v):>6}{statistics.fmean(v):>8.2f}"
              f"{statistics.median(v):>8.2f}"
              f"{sum(1 for x in v if x < -3):>7}"
              f"{sum(1 for x in v if x < -4):>7}"
              f"{sum(1 for x in v if x < -5):>7}")

    # 3. the operating curve, scored like round 1: sensitivity against how much
    # sequence is kept, reported for rare families separately
    rbz_cols = defaultdict(set)
    loci_by_cluster = defaultdict(list)
    for l in L:
        loci_by_cluster[l["cluster"]].append(l)
        rbz_cols[l["cluster"]].update(range(int(l["col_lo"]),
                                            int(l["col_hi"]) + 1))
    rare = {"new_vs5", "hairpin-meta", "twister-P1"}
    n_rare = sum(1 for l in L
                 if (l["cms"].split(",")[0] if l["cms"] else "") in rare)
    n_hh = len(L) - n_rare

    print(f"\n=== operating curve ({len(L)} loci: {n_hh} hammerhead, "
          f"{n_rare} rare)")
    print(f"{'z cut':>7}{'windows':>9}{'keep%':>8}{'col_prec':>10}"
          f"{'sens_all':>10}{'sens_hh':>9}{'sens_rare':>11}")
    base = (sum(len(v) for v in rbz_cols.values())
            / max(1, sum(alen.values())))
    for cut in (-1, -1.5, -2, -2.5, -3, -3.5, -4, -4.5, -5, -6, -7):
        flagged = defaultdict(list)
        n_win = 0
        for z in Z:
            if float(z["z_best"]) <= cut:
                flagged[z["cluster"]].append((int(z["col_lo"]),
                                              int(z["col_hi"])))
                n_win += 1
        kept = on_rbz = 0
        f_all = f_hh = f_rare = 0
        for cn, n in alen.items():
            cols = set()
            for a, b in merge(flagged.get(cn, []), args.merge_gap):
                cols.update(range(a, b + 1))
            kept += len(cols)
            on_rbz += len(cols & rbz_cols.get(cn, set()))
            for l in loci_by_cluster.get(cn, []):
                sp = set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
                if len(sp & cols) >= args.min_found * len(sp):
                    f_all += 1
                    fam = l["cms"].split(",")[0] if l["cms"] else ""
                    if fam in rare:
                        f_rare += 1
                    else:
                        f_hh += 1
        tot = sum(alen.values())
        print(f"{cut:>7.1f}{n_win:>9}{100.0 * kept / tot:>8.1f}"
              f"{on_rbz / max(1, kept):>10.3f}"
              f"{f_all / len(L):>10.3f}{f_hh / max(1, n_hh):>9.3f}"
              f"{f_rare / max(1, n_rare):>11.3f}")
    print(f"\nbaseline: ribozyme columns are {100 * base:.1f}% of all columns")

    print("\n=== the 25 rare-family loci individually")
    print(f"{'locus':<14}{'family':<16}{'width':>6}{'best z':>8}")
    for best, lid, fam, span in sorted(locus_best):
        if fam in rare:
            print(f"{lid:<14}{fam:<16}{span:>6}{best:>8.2f}")


if __name__ == "__main__":
    main()
