#!/usr/bin/env python3
"""Re-sweep the structure/recurrence weight on precision, not AUC.

The committed rbzness is an unweighted mean. An earlier sweep scored on AUC
preferred w = 0.75 toward structure, worth +0.029 AUC. That sweep was measuring
the wrong thing. On the masked-dez benchmark the two features have all but
identical AUC, structure 0.7218 and recurrence 0.7208, yet structure returns 0%
recall at 50% precision where recurrence returns 55.6%. AUC is an average over
every threshold and a screen only ever runs in the tail, so a weight chosen on
AUC can be actively harmful.

This sweeps w in score = w*structure + (1-w)*recurrence and scores each weight
by recall at fixed precision, cross-validated by CLUSTER. Folding by window
would leak: windows of one family share an alignment.
"""

import argparse
import os
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_rbzness import load_grid                             # noqa: E402
from rbz_dez_masked import score_all, recall_at_precision     # noqa: E402


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--folds", type=int, default=5)
    p.add_argument("--out", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    obs = score_all(load_grid(args.grid, "dez"))

    def has_cm(v):
        c = (v.get("cms") or "").strip()
        return c not in ("", "-", "NA")

    use = [v for v in obs if v["tp"] or not has_cm(v)]
    print(f"masked dez: {sum(1 for v in use if v['tp']):,} positives, "
          f"{sum(1 for v in use if not v['tp']):,} negatives\n")

    ws = [i / 10.0 for i in range(11)]
    print("in-sample recall at fixed precision, by weight")
    print(f"{'w (structure)':>14}{'prec>=50%':>11}{'prec>=70%':>11}"
          f"{'prec>=80%':>11}")
    best_in = {}
    for w in ws:
        sc = [(w * v["structure"] + (1 - w) * v["recurrence"], v["tp"])
              for v in use]
        rr = [recall_at_precision(sc, t)[0] for t in (0.5, 0.7, 0.8)]
        for t, r in zip((0.5, 0.7, 0.8), rr):
            if r > best_in.get(t, (0, 0))[0]:
                best_in[t] = (r, w)
        tag = "  <- committed" if abs(w - 0.5) < 1e-9 else (
            "  <- AUC pick" if abs(w - 0.75) < 0.051 and
            abs(w - 0.8) < 1e-9 else "")
        print(f"{w:>14.1f}" + "".join(f"{x:>11.1%}" for x in rr) + tag)
    for t in (0.5, 0.7, 0.8):
        print(f"  best in-sample at precision {t:.0%}: w={best_in[t][1]:.1f}, "
              f"recall {best_in[t][0]:.1%}")

    # cross-validate the CHOICE of w, folding by cluster
    cl = sorted({v["cluster"] for v in use})
    folds = [cl[i::args.folds] for i in range(args.folds)]
    print(f"\n{args.folds}-fold cross-validated by cluster "
          f"({len(cl)} families)")
    print(f"{'precision':>11}{'picks':>26}{'held-out recall':>18}")
    out_rows = []
    for t in (0.5, 0.7, 0.8):
        picks, recs = [], []
        for i in range(args.folds):
            te = set(folds[i])
            tr = [v for v in use if v["cluster"] not in te]
            te_v = [v for v in use if v["cluster"] in te]
            best = (-1.0, 0.5)
            for w in ws:
                sc = [(w * v["structure"] + (1 - w) * v["recurrence"], v["tp"])
                      for v in tr]
                r = recall_at_precision(sc, t)[0]
                if r > best[0]:
                    best = (r, w)
            w = best[1]
            picks.append(w)
            sc = [(w * v["structure"] + (1 - w) * v["recurrence"], v["tp"])
                  for v in te_v]
            recs.append(recall_at_precision(sc, t)[0])
        print(f"{t:>11.0%}{str([f'{x:.1f}' for x in picks]):>26}"
              f"{statistics.mean(recs):>18.1%}")
        out_rows.append((t, picks, statistics.mean(recs)))

    # what the committed and the AUC-chosen weights actually deliver
    print("\nheld-out comparison of fixed weights")
    print(f"{'weight':>22}{'prec>=50%':>11}{'prec>=70%':>11}{'prec>=80%':>11}")
    for lab, w in (("0.5, committed", 0.5), ("0.75, the AUC pick", 0.75),
                   ("0.0, recurrence only", 0.0),
                   ("1.0, structure only", 1.0)):
        rr = []
        for t in (0.5, 0.7, 0.8):
            vals = []
            for i in range(args.folds):
                te = set(folds[i])
                sc = [(w * v["structure"] + (1 - w) * v["recurrence"], v["tp"])
                      for v in use if v["cluster"] in te]
                vals.append(recall_at_precision(sc, t)[0])
            rr.append(statistics.mean(vals))
        print(f"{lab:>22}" + "".join(f"{x:>11.1%}" for x in rr))

    with open(args.out, "w") as fh:
        print("precision\tpicks\theld_out_recall", file=fh)
        for t, picks, r in out_rows:
            print(f"{t}\t{','.join(f'{x:.1f}' for x in picks)}\t{r:.4f}",
                  file=fh)


if __name__ == "__main__":
    main()
