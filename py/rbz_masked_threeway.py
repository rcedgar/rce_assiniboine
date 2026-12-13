#!/usr/bin/env python3
"""Three-way window labels: clean positive, clean background, and flagged.

The masked-dez benchmark treated any window with no CM named in the manifest as
background. That column is only filled when a window covers at least half a
ribozyme, so a window clipping the FLANK of one in nearly every member was
served as clean background. 3,053 of 13,488 such windows, 22.6%, have at least
one member with a CM hit overlapping them.

Worse than the arithmetic is what it does to the measurement, because those are
the most ribozyme-like windows available. They were counted as false positives
whenever the score fired on them, so precision came out pessimistic exactly
where the score was working.

The fix needs the fraction of a window's OWN members carrying a CM hit that
overlaps it, which occupancy cannot give since it divides by the annotated
count. rbz_window_grid.py now emits n_cmpos and frac_cmpos. The three labels:

  positive    on_target AND frac_cmpos >= --hi. Meaningful coverage, and
              essentially every member has it, so the window is unambiguous.
  background  frac_cmpos == 0. No member has any CM hit overlapping at all.
  flagged     everything else. Either coverage is partial, or some members are
              CM-positive and others are not. The second case is the
              interesting one: those CM-negative members may be diverged
              variants the model does not hit, which makes them candidates
              rather than errors. Excluded from BOTH roles and written out.

Reports the old and new benchmark side by side, since the point is the size of
the difference.
"""

import argparse
import csv
import os
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_rbzness import read_tsv, fit, WIDTHS, FEATURES        # noqa: E402
from rbz_dez_masked import recall_at_precision                 # noqa: E402
from rbz_recurrence_strand import auc                          # noqa: E402


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid",
                   help="for alifold_plus, windows, self_paired, end_dist")
    p.add_argument("--manifest", required=True,
                   help="manifest.tsv carrying frac_cmpos")
    p.add_argument("--hi", type=float, default=0.9)
    p.add_argument("--out", required=True)
    p.add_argument("--flagged", required=True)
    p.add_argument("--scores-out", help="label<TAB>score, for the plots")
    return p.parse_args()


def main():
    args = parse_args()
    g = args.grid
    man = {r["model"]: r for r in csv.DictReader(open(args.manifest),
                                                 delimiter="\t")}
    if "frac_cmpos" not in next(iter(man.values())):
        raise SystemExit("manifest has no frac_cmpos; rerun rbz_window_grid.py")
    ali = {r["model"]: r for r in read_tsv(f"{g}/alifold_plus.tsv")}
    win = {r["model"]: r for r in read_tsv(f"{g}/windows.tsv")}
    sp = {r["model"]: float(r["self_paired"])
          for r in read_tsv(f"{g}/self_paired.tsv")}
    ed = {r["model"]: float(r["end_dist"])
          for r in read_tsv(f"{g}/end_dist.tsv")}

    rows = []
    for m, r in man.items():
        if m not in ali or m not in win or m not in sp or m not in ed:
            continue
        cms = (r.get("cms") or "").strip()
        f = float(r["frac_cmpos"])
        rows.append(dict(
            model=m, cluster=r["cluster"], width=int(r["window"]),
            on=r["on_target"] == "yes", has_cm=cms not in ("", "-", "NA"),
            frac=f, n_cmpos=int(r["n_cmpos"]), n_seqs=int(r["n_seqs"]),
            col_lo=int(r["col_lo"]), col_hi=int(r["col_hi"]), cms=cms,
            npairs=-float(ali[m]["n_pairs"]), cross=-float(win[m]["outlier"]),
            sp=sp[m], ed=ed[m]))

    for name, key in FEATURES:
        for W in WIDTHS:
            bw = [r for r in rows if r["width"] == W]
            if len(bw) < 200:
                continue
            co = fit([r[key] for r in bw],
                     [[1.0, r["sp"], r["ed"]] for r in bw])
            res = [r[key] - (co[0] + co[1] * r["sp"] + co[2] * r["ed"])
                   for r in bw]
            m0 = statistics.median(res)
            mad = statistics.median([abs(x - m0) for x in res]) or 1e-9
            for r, v in zip(bw, res):
                r[name] = -((v - m0) / (1.4826 * mad))
    rows = [r for r in rows if all(n in r for n, _ in FEATURES)]
    for r in rows:
        r["rbzness"] = (r["structure"] + r["recurrence"]) / 2.0

    # old labels
    old_pos = [r for r in rows if r["on"]]
    old_neg = [r for r in rows if not r["on"] and not r["has_cm"]]
    # new labels
    new_pos = [r for r in rows if r["on"] and r["frac"] >= args.hi]
    new_neg = [r for r in rows if r["frac"] == 0.0]
    flagged = [r for r in rows if r not in new_pos and r not in new_neg]

    print(f"{len(rows):,} windows\n")
    print(f"{'benchmark':<10}{'positives':>11}{'background':>12}"
          f"{'excluded':>10}{'base rate':>11}")
    for lab, p, n in (("old", old_pos, old_neg), ("new", new_pos, new_neg)):
        print(f"{lab:<10}{len(p):>11,}{len(n):>12,}"
              f"{len(rows)-len(p)-len(n):>10,}{len(p)/(len(p)+len(n)):>11.1%}")

    print(f"\ncontamination removed from the background: "
          f"{len(old_neg)-len([r for r in old_neg if r['frac']==0]):,} of "
          f"{len(old_neg):,} old background windows had a CM hit overlapping")

    print(f"\n{'benchmark':<10}{'AUC':>8}{'rec@50%':>9}{'rec@70%':>9}"
          f"{'rec@80%':>9}{'rec@90%':>9}")
    res = []
    for lab, p, n in (("old", old_pos, old_neg), ("new", new_pos, new_neg)):
        a = auc([r["rbzness"] for r in p], [r["rbzness"] for r in n])
        sc = [(r["rbzness"], True) for r in p] + \
             [(r["rbzness"], False) for r in n]
        rr = [recall_at_precision(sc, t)[0] for t in (0.5, 0.7, 0.8, 0.9)]
        print(f"{lab:<10}{a:>8.4f}" + "".join(f"{x:>9.1%}" for x in rr))
        res.append((lab, a, rr))

    # family-level localisation, the headline number
    print(f"\n{'benchmark':<10}{'families':>10}{'top-1':>9}{'top-3':>9}")
    for lab, p, n in (("old", old_pos, old_neg), ("new", new_pos, new_neg)):
        byf = defaultdict(list)
        for r in p:
            byf[r["cluster"]].append((r["rbzness"], True))
        for r in n:
            byf[r["cluster"]].append((r["rbzness"], False))
        byf = {k: v for k, v in byf.items() if any(y for _, y in v)}
        t1 = t3 = 0
        for k, v in byf.items():
            s = sorted(v, key=lambda t: -t[0])
            t1 += s[0][1]
            t3 += any(y for _, y in s[:3])
        print(f"{lab:<10}{len(byf):>10}{t1/len(byf):>9.1%}{t3/len(byf):>9.1%}")

    # the flagged windows that are genuinely mixed, the candidate set
    mixed = [r for r in flagged if 0 < r["frac"] < args.hi and r["on"]]
    print(f"\n{len(flagged):,} flagged windows, of which {len(mixed):,} are "
          f"mixed AND on target:")
    print("  i.e. meaningful ribozyme coverage, but only some members are "
          "CM-positive.")
    print(f"  They span {len({r['cluster'] for r in mixed})} families and "
          f"{sum(r['n_seqs']-r['n_cmpos'] for r in mixed):,} member-windows "
          f"are CM-negative inside them.")

    with open(args.out, "w") as fh:
        print("benchmark\tauc\trec50\trec70\trec80\trec90", file=fh)
        for lab, a, rr in res:
            print(f"{lab}\t{a:.4f}\t" + "\t".join(f"{x:.4f}" for x in rr),
                  file=fh)
    with open(args.flagged, "w") as fh:
        print("cluster\tmodel\tcol_lo\tcol_hi\tn_seqs\tn_cmpos\tfrac_cmpos\t"
              "on_target\tcms\trbzness", file=fh)
        for r in sorted(flagged, key=lambda r: -r["rbzness"]):
            print(f'{r["cluster"]}\t{r["model"]}\t{r["col_lo"]}\t{r["col_hi"]}\t'
                  f'{r["n_seqs"]}\t{r["n_cmpos"]}\t{r["frac"]:.3f}\t'
                  f'{"yes" if r["on"] else "no"}\t{r["cms"]}\t'
                  f'{r["rbzness"]:.3f}', file=fh)
    if args.scores_out:
        pset, nset = set(id(r) for r in new_pos), set(id(r) for r in new_neg)
        with open(args.scores_out, "w") as fh:
            for r in rows:
                lab = ("pos" if id(r) in pset
                       else "neg" if id(r) in nset else "flag")
                print(f'{lab}\t{r["rbzness"]:.4f}', file=fh)
        print(f"wrote {args.scores_out}")
    print(f"\nwrote {args.out} and {args.flagged}")


if __name__ == "__main__":
    main()
