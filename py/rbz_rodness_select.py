#!/usr/bin/env python3
"""Select the rodness-matched background families.

The constraint that decides this build is supply, not screening. Rod-like AND
large AND diverse is rare: at dez's rodness threshold of 0.13 only 239 clusters
leave 8 survivors at nr85, fewer than the 258 families already in use. Keeping
more survivors by dereplicating less aggressively is what buys supply, at the
cost of a more conserved set.

  families with >= 8 survivors, by dereplication level and rodness cut
    derep  keep rate   <=0.10   <=0.13   <=0.16   <=0.20
    nr85       0.068       84      239      687    2,168
    nr90       0.095      140      372    1,043    3,257
    nr95       0.130      220      558    1,529    4,596

The rule used here: take the N most rod-like families such that the set's
MEDIAN rodness still falls inside dez's interquartile range, <= 0.127. That
picks nr95 at N = 1000, against 410 for nr85 and 650 for nr90.

The identity cost is accepted deliberately. A more conserved background finds
more consensus pairs and so scores higher on the structure feature, which makes
it a harsher negative set and understates performance -- a conservative bias.
The rodness gap is not conservative: it breaks rod-geometry features outright,
since a poor rod has no meaningful partner map.
"""

import argparse
import csv
import os
import shutil
import statistics


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--survivors", required=True)
    p.add_argument("--screen", required=True)
    p.add_argument("--src", required=True, help="pool/nrID directory")
    p.add_argument("--n", type=int, default=1000)
    p.add_argument("--min-members", type=int, default=8)
    p.add_argument("--min-len", type=float, default=250)
    p.add_argument("--max-len", type=float, default=1500)
    p.add_argument("--max-median-rodness", type=float, default=0.127,
                   help="dez q3; the set median must stay inside dez's IQR")
    p.add_argument("--outdir", required=True)
    p.add_argument("--out", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    rod = {r["cluster"]: float(r["median_rodness"])
           for r in csv.DictReader(open(args.screen), delimiter="\t")}
    rows = [r for r in csv.DictReader(open(args.survivors), delimiter="\t")
            if int(r["nr_size"]) >= args.min_members
            and args.min_len <= float(r["mean_len"]) <= args.max_len
            and r["cluster"] in rod]
    rows.sort(key=lambda r: rod[r["cluster"]])
    sel = rows[:args.n]
    med = statistics.median([rod[r["cluster"]] for r in sel])
    if med > args.max_median_rodness:
        raise SystemExit(f"median rodness {med:.3f} exceeds "
                         f"{args.max_median_rodness}; lower --n")

    os.makedirs(args.outdir, exist_ok=True)
    n = 0
    with open(args.out, "w") as fh:
        print("family\tcluster\tscreen_rodness\tnr_size\tmean_len", file=fh)
        for i, r in enumerate(sel, 1):
            src = os.path.join(args.src, f"cluster{r['cluster']}.fa")
            if not os.path.exists(src):
                continue
            n += 1
            shutil.copy(src, os.path.join(args.outdir, f"cluster{n}.fna"))
            print(f"{n}\t{r['cluster']}\t{rod[r['cluster']]:.4f}\t"
                  f"{r['nr_size']}\t{r['mean_len']}", file=fh)
    v = sorted(rod[r["cluster"]] for r in sel)
    print(f"selected {n} families from {len(rows):,} eligible")
    print(f"  screen rodness  q1 {v[len(v)//4]:.3f}  median {v[len(v)//2]:.3f}"
          f"  q3 {v[3*len(v)//4]:.3f}")
    print(f"  dez             q1 0.006  median 0.066  q3 0.127")
    print(f"  old background  median 0.248")
    sz = [int(r["nr_size"]) for r in sel]
    ln = [float(r["mean_len"]) for r in sel]
    print(f"  members/family  median {statistics.median(sz):.0f}"
          f"   length median {statistics.median(ln):.0f}")
    print(f"wrote {args.outdir} and {args.out}")


if __name__ == "__main__":
    main()
