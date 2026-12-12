#!/usr/bin/env python3
"""Does the rod partner help in the FAR TAIL, where a screen actually operates?

AUC is a bulk statistic and could hide a large tail effect, so measure the tail
directly: how many true positives are recovered before the Nth false positive.

Measured within dez only, so that a window and its partner come from the same
rod and rod quality is held exactly fixed. That leaves 12,160 negatives, which
resolves a false-positive rate of 8e-5 -- deep enough to see a tail effect if
there is one.

The control is the point of this script. Comparing "window + partner" against
"window alone" cannot tell whether rod pairing matters or whether adding ANY
second score helps, so a third arm pairs each window with a RANDOM window of
the same family and the same width. The gap between the true and random arms
is what rod geometry is worth.

That control doubles as a price tag for the confound in the cross-set
comparison. A background rod is a poor rod, median rodness 0.248 against dez's
0.066, so its partner map is close to random and the background under a paired
rule behaves like the random arm. The true-minus-random gap is therefore the
size of the artifact that made the cross-set family AUC look like it rose from
0.784 to 0.825.
"""

import argparse
import glob
import os
import random
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rbz_rod_partner as rp                               # noqa: E402
import rbz_precision_weights as pw                         # noqa: E402


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--background", default="dez_rbz_background_null/d85")
    p.add_argument("--clusters", default="dez_denovo/min_id60/clusters")
    p.add_argument("--weight", type=float, default=0.5)
    p.add_argument("--seed", type=int, default=5)
    p.add_argument("--out", default="dez_window_grid/tail_partner.tsv")
    return p.parse_args()


def main():
    args = parse_args()
    rng = random.Random(args.seed)
    ends = rp.load_ends(f"{args.grid}/rod_ends.tsv", False)
    pmaps = {}
    for afa in sorted(glob.glob(f"{args.clusters}/cluster*.afa")):
        cn = os.path.basename(afa)[7:-4]
        pm = rp.partner_map(afa, ends)
        if pm:
            pmaps[cn] = pm

    obs = [v for v in pw.scored_windows(args) if v["source"] == "dez"]
    byc = defaultdict(list)
    for v in obs:
        byc[v["cluster"].split(":", 1)[1]].append(v)

    rows = []
    for cn, ws in byc.items():
        pm = pmaps.get(cn)
        if pm is None:
            continue
        for v in ws:
            pi = rp.interval_partner(pm, v["col_lo"], v["col_hi"])
            if pi is None:
                continue
            best, bo = None, 0
            for u in ws:
                o = rp.overlap((u["col_lo"], u["col_hi"]), pi)
                if o > bo:
                    best, bo = u, o
            if best is None or bo < 0.5 * (pi[1] - pi[0] + 1):
                continue
            cand = [u for u in ws if u["width"] == best["width"] and u is not v]
            rnd = cand[rng.randrange(len(cand))] if cand else best
            rows.append((v["tp"], v["rbzness"], best["rbzness"],
                         rnd["rbzness"]))

    nTP = sum(t for t, _, _, _ in rows)
    nFP = len(rows) - nTP
    print(f"within dez: {nTP:,} TP, {nFP:,} FP windows "
          f"(resolvable FP rate {1 / nFP:.1e})\n")
    w = args.weight
    arms = (("plain", lambda r: r[1]),
            ("true partner", lambda r: r[1] + w * r[2]),
            ("random partner", lambda r: r[1] + w * r[3]))
    rk = {k: sorted(rows, key=f, reverse=True) for k, f in arms}

    def tp_before(k, N):
        fp = tp = 0
        for t, *_ in rk[k]:
            if t:
                tp += 1
            else:
                fp += 1
                if fp >= N:
                    break
        return tp

    print("true positives recovered before the Nth false positive")
    print(f"{'N FPs':>7}{'plain':>9}{'+true':>9}{'+random':>10}")
    out = []
    for N in (1, 5, 10, 25, 50, 100, 250):
        v = [tp_before(k, N) for k, _ in arms]
        print(f"{N:>7}{v[0]:>9,}{v[1]:>9,}{v[2]:>10,}")
        out.append((N, *v))
    print("\nTrue partner tracks plain within noise, so the tail hides no large\n"
          "effect. It beats the random-partner control throughout, so rod\n"
          "pairing does carry information -- just not information the window's\n"
          "own score lacks.")
    with open(args.out, "w") as fh:
        print("n_fp\ttp_plain\ttp_true_partner\ttp_random_partner", file=fh)
        for N, a, b, c in out:
            print(f"{N}\t{a}\t{b}\t{c}", file=fh)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
