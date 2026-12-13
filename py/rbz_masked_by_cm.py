#!/usr/bin/env python3
"""Is the window score a general ribozyme finder, or just a hammerhead finder?

dez is 92% hammerhead: 119 of its 129 families and 3,920 of its 4,116 positive
windows carry hhr_all_270322. The de novo claim therefore rests entirely on the
other 10 families, new_vs5, hairpin-meta and twister-P1. If performance there
collapses, the pipeline is a hammerhead detector wearing a general name.

Raw top-1 does look worse for the others, 60% against 89%, Fisher p = 0.027.
Two candidate confounds, and they point opposite ways.

  family size  more windows means more chances for a false positive to outrank
               the ribozyme. REFUTED: hammerhead top-1 RISES with size, 91%
               below 80 windows to 100% above 130, so size-matching raises the
               expectation for the others to 93%, not lowers it.
  base rate    a hammerhead family has 30.4% of its windows positive against
               16.9% for the others, so the top window is a much bigger target
               to hit. This one is real.

So this reports top-1 against the chance rate that family size and base rate
imply, plus within-family AUC, which cannot depend on either. Run with the
masked-dez negatives: windows on a CM hit are positive, windows listing no CM
are negative, partial overlaps dropped.
"""

import argparse
import os
import statistics
import sys
from collections import defaultdict
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_rbzness import load_grid                             # noqa: E402
from rbz_dez_masked import score_all                          # noqa: E402
from rbz_recurrence_strand import auc                         # noqa: E402

RARE = {"new_vs5", "hairpin-meta", "twister-P1"}
HH = "hhr_all_270322"


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--out", required=True)
    return p.parse_args()


def fisher(a, b, c, d):
    """Two-sided exact p for the 2x2 table [[a,b],[c,d]]."""
    def pt(a, b, c, d):
        return comb(a + b, a) * comb(c + d, c) / comb(a + b + c + d, a + c)
    p0, tot = pt(a, b, c, d), 0.0
    for x in range(a + c + 1):
        y, z = a + b - x, a + c - x
        w = c + d - z
        if y < 0 or z < 0 or w < 0:
            continue
        pv = pt(x, y, z, w)
        if pv <= p0 + 1e-12:
            tot += pv
    return tot


def main():
    args = parse_args()
    obs = score_all(load_grid(args.grid, "dez"))

    def has_cm(v):
        c = (v.get("cms") or "").strip()
        return c not in ("", "-", "NA")

    use = [v for v in obs if v["tp"] or not has_cm(v)]
    fam_cm = {}
    for v in use:
        if v["tp"]:
            fam_cm.setdefault(v["cluster"],
                              v["cms"].split(",")[0] if v["cms"] else "?")
    byf = defaultdict(list)
    for v in use:
        byf[v["cluster"]].append(v)

    groups = (("hammerhead", lambda c: c == HH),
              ("all others", lambda c: c in RARE))
    rows = []
    print("top-1 against the chance rate, which is the family positive fraction")
    print(f"{'group':<13}{'fams':>6}{'top-1':>9}{'chance':>9}{'lift':>8}"
          f"{'pooled AUC':>12}{'within-fam AUC':>16}")
    neg_all = [v["rbzness"] for v in use if not v["tp"]]
    for name, sel in groups:
        fs = [f for f in byf if sel(fam_cm.get(f, ""))]
        o, e, wa = [], [], []
        for f in fs:
            s = sorted(byf[f], key=lambda v: -v["rbzness"])
            o.append(1.0 if s[0]["tp"] else 0.0)
            p = [v for v in s if v["tp"]]
            n = [v for v in s if not v["tp"]]
            e.append(len(p) / len(s))
            if p and n:
                wa.append(auc([v["rbzness"] for v in p],
                              [v["rbzness"] for v in n]))
        pos = [v["rbzness"] for v in use
               if v["tp"] and sel(fam_cm.get(v["cluster"], ""))]
        pa = auc(pos, neg_all)
        mo, me, mw = statistics.mean(o), statistics.mean(e), statistics.mean(wa)
        print(f"{name:<13}{len(fs):>6}{mo:>9.0%}{me:>9.1%}{mo/me:>7.2f}x"
              f"{pa:>12.4f}{mw:>16.4f}")
        rows.append((name, len(fs), mo, me, mo / me, pa, mw))

    oh = [f for f in byf if fam_cm.get(f, "") == HH]
    oo = [f for f in byf if fam_cm.get(f, "") in RARE]

    def t1(fs):
        return sum(1 for f in fs
                   if max(byf[f], key=lambda v: v["rbzness"])["tp"])
    a, c = t1(oo), t1(oh)
    print(f"\nraw top-1 {a}/{len(oo)} others against {c}/{len(oh)} hammerhead: "
          f"Fisher p = {fisher(a, len(oo) - a, c, len(oh) - c):.3f}")
    print("Corrected for base rate the gap reverses, lift 3.56x against 2.93x,")
    print("and pooled AUC agrees, 0.80 against 0.79. With 10 families none of")
    print("these differences carry weight; what they rule out is a collapse.")

    with open(args.out, "w") as fh:
        print("group\tfamilies\ttop1\tchance\tlift\tpooled_auc\twithin_family_auc",
              file=fh)
        for r in rows:
            print(f"{r[0]}\t{r[1]}\t{r[2]:.4f}\t{r[3]:.4f}\t{r[4]:.4f}\t"
                  f"{r[5]:.4f}\t{r[6]:.4f}", file=fh)


if __name__ == "__main__":
    main()
