#!/usr/bin/env python3
"""Score dez against itself: known ribozymes masked out, the rest as negatives.

Every external background tried has failed on some axis, because a set of
circle families matching dez in length, identity, flatness and family size
while containing no ribozyme does not exist in ROD. dez masked against itself
sidesteps that entirely. The negatives are windows of the SAME families, so
length, within-family identity, flatness, family size, composition and real
cross-cluster homology all match by construction, and recurrence still means
something, which it would not for synthetic families.

Masking has to be stricter than the manifest's on_target flag, which is a
coverage threshold: 180 windows are flagged no while still overlapping a CM hit,
by up to 0.498 of their width. Those hold part of a ribozyme and are dropped
rather than counted as negatives. A clean negative is a window listing no CM at
all.

What this measures is localisation: given a VLE, can the score find the
ribozyme inside it. It does NOT measure the genome-wide false-positive rate,
which is the separate job of the flatness and pct_bulge stage. The two stages
together are what a screen does, and each has a negative set of its own.

The negatives are conservative. A VLE's non-ribozyme regions carry other
functional signal, replication elements, the ambisense ORF, processing sites,
so they are harder than a true null and precision comes out pessimistic.
"""

import argparse
import os
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_rbzness import load_grid, fit, WIDTHS, FEATURES     # noqa: E402


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--out", required=True)
    p.add_argument("--candidates", required=True)
    p.add_argument("--top", type=int, default=40)
    return p.parse_args()


def score_all(obs):
    """rbzness per window, residualised per width on rod geometry, no labels."""
    coef, cen = {}, {}
    for W in WIDTHS:
        bw = [v for v in obs if v["width"] == W]
        if len(bw) < 200:
            continue
        for _, key in FEATURES:
            co = fit([v[key] for v in bw],
                     [[1.0, v["sp"], v["ed"]] for v in bw])
            res = [v[key] - (co[0] + co[1] * v["sp"] + co[2] * v["ed"])
                   for v in bw]
            med = statistics.median(res)
            mad = statistics.median([abs(x - med) for x in res]) or 1e-9
            coef[(W, key)] = co
            cen[(W, key)] = (med, 1.4826 * mad)
    out = []
    for v in obs:
        ok = True
        for name, key in FEATURES:
            if (v["width"], key) not in coef:
                ok = False
                break
            a, b, c = coef[(v["width"], key)]
            med, sd = cen[(v["width"], key)]
            v[name] = -(((v[key] - (a + b * v["sp"] + c * v["ed"])) - med) / sd)
        if ok:
            v["rbzness"] = (v["structure"] + v["recurrence"]) / 2.0
            out.append(v)
    return out


def recall_at_precision(scored, target):
    s = sorted(scored, key=lambda t: -t[0])
    npos = sum(1 for _, y in s if y)
    tp = fp = 0
    best = (0.0, None, 0.0)
    for sc, y in s:
        if y:
            tp += 1
        else:
            fp += 1
        if tp + fp < 20:
            continue
        if tp / (tp + fp) >= target and tp / npos > best[0]:
            best = (tp / npos, sc, tp / (tp + fp))
    return best


def main():
    args = parse_args()
    raw = load_grid(args.grid, "dez")
    if not raw:
        raise SystemExit(f"no window grid in {args.grid}")
    obs = score_all(raw)

    def has_cm(v):
        c = (v.get("cms") or "").strip()
        return c not in ("", "-", "NA")

    pos = [v for v in obs if v["tp"]]
    neg = [v for v in obs if not v["tp"] and not has_cm(v)]
    amb = [v for v in obs if not v["tp"] and has_cm(v)]
    print(f"{len(obs):,} dez windows scored")
    print(f"  positives, on a CM hit      {len(pos):>7,}")
    print(f"  negatives, no CM at all     {len(neg):>7,}")
    print(f"  dropped, partial CM overlap {len(amb):>7,}")
    base = len(pos) / (len(pos) + len(neg))
    print(f"  base rate {base:.1%}\n")

    scored = [(v["rbzness"], True) for v in pos] + \
             [(v["rbzness"], False) for v in neg]
    print("recall at fixed precision, within dez")
    print(f"{'precision':>11}{'recall':>9}{'rbzness':>10}{'actual prec':>13}")
    for t in (0.50, 0.70, 0.80, 0.90):
        r, sc, ap = recall_at_precision(scored, t)
        if sc is None:
            print(f"{t:>11.0%}{'unreachable':>9}")
        else:
            print(f"{t:>11.0%}{r:>9.1%}{sc:>10.2f}{ap:>13.1%}")

    # per family: is the top-scoring window a ribozyme?
    byf = defaultdict(list)
    for v in pos + neg:
        byf[v["cluster"]].append(v)
    top1 = sum(1 for f, vs in byf.items()
               if max(vs, key=lambda v: v["rbzness"])["tp"])
    top3 = 0
    for f, vs in byf.items():
        s = sorted(vs, key=lambda v: -v["rbzness"])[:3]
        top3 += any(v["tp"] for v in s)
    print(f"\nper family, {len(byf)} families")
    print(f"  top-ranked window is a ribozyme      {top1:>4} / {len(byf)} "
          f"= {top1/len(byf):.1%}")
    print(f"  a ribozyme in the top 3 windows      {top3:>4} / {len(byf)} "
          f"= {top3/len(byf):.1%}")

    with open(args.out, "w") as fh:
        print("metric\tvalue", file=fh)
        print(f"windows\t{len(obs)}", file=fh)
        print(f"positives\t{len(pos)}", file=fh)
        print(f"negatives\t{len(neg)}", file=fh)
        print(f"dropped_partial\t{len(amb)}", file=fh)
        print(f"base_rate\t{base:.4f}", file=fh)
        for t in (0.50, 0.70, 0.80, 0.90):
            r, sc, ap = recall_at_precision(scored, t)
            print(f"recall_at_prec_{int(t*100)}\t{r:.4f}", file=fh)
        print(f"family_top1\t{top1/len(byf):.4f}", file=fh)
        print(f"family_top3\t{top3/len(byf):.4f}", file=fh)

    # the highest-scoring windows carrying no CM: novel candidates, or the FPs
    # that set the ceiling. Either way these are the ones to look at.
    with open(args.candidates, "w") as fh:
        print("rank\tcluster\trbzness\tstructure\trecurrence\twidth\t"
              "col_lo\tcol_hi", file=fh)
        for i, v in enumerate(sorted(neg, key=lambda v: -v["rbzness"])
                              [:args.top], 1):
            print(f'{i}\t{v["cluster"]}\t{v["rbzness"]:.3f}\t'
                  f'{v["structure"]:.3f}\t{v["recurrence"]:.3f}\t'
                  f'{v["width"]}\t{v["col_lo"]}\t{v["col_hi"]}', file=fh)
    nf = len({v["cluster"] for v in sorted(neg, key=lambda v: -v["rbzness"])
              [:args.top]})
    print(f"\ntop {args.top} CM-free windows span {nf} families -> "
          f"{args.candidates}")


if __name__ == "__main__":
    main()
