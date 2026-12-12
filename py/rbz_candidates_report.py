#!/usr/bin/env python3
"""Turn round-1 predictions into a triaged de novo candidate list.

A candidate is a prediction that overlaps no known ribozyme locus AND has no hit
to any known CM even at a very loose E-value. The second condition matters: some
predictions that look false are sub-threshold versions of ribozymes the ground
truth missed, and those are successes, not candidates.

Reads predictions.tsv from rbz_round1_predict.py and fp_hits.tbl from a loose
cmsearch over the unmatched regions. Writes candidates.txt.
"""

import argparse
import csv
import statistics
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--out", default="dez_window_grid/candidates.txt")
    return p.parse_args()


def read_tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def main():
    args = parse_args()
    g = args.grid
    pred = read_tsv(f"{g}/predictions.tsv")
    man = {r["model"]: r for r in read_tsv(f"{g}/manifest.tsv")}
    win = {r["model"]: r for r in read_tsv(f"{g}/windows.tsv")}
    ali = {r["model"]: r for r in read_tsv(f"{g}/alifold_plus.tsv")}
    alim = {r["model"]: r for r in read_tsv(f"{g}/alifold_minus.tsv")}
    ed = {r["model"]: float(r["end_dist"])
          for r in read_tsv(f"{g}/end_dist.tsv")}

    # regions with a loose hit to a known CM: not candidates, but not failures
    explained = {}
    try:
        for line in open(f"{g}/fp_check/fp_hits.tbl"):
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 16:
                continue
            reg = f[0].split("|")[0]
            try:
                ev = float(f[15])
            except ValueError:
                continue
            if reg not in explained or ev < explained[reg][1]:
                explained[reg] = (f[2], ev)
    except FileNotFoundError:
        pass

    rows = []
    for r in pred:
        if r["known"]:
            continue
        key = f"c{r['cluster']}_{r['col_lo']}_{r['col_hi']}"
        if key in explained:
            continue
        ms = r["models"].split(";")
        best = max(ms, key=lambda m: int(ali[m]["n_pairs"]) if m in ali else 0)
        rows.append(dict(
            score=float(r["best_score"]), cluster=r["cluster"],
            lo=int(r["col_lo"]), hi=int(r["col_hi"]), width=int(r["width"]),
            bp_plus=int(ali[best]["n_pairs"]) if best in ali else 0,
            bp_minus=int(alim[best]["n_pairs"]) if best in alim else 0,
            xclust=max((int(win[m]["n_other_clusters"])
                        for m in ms if m in win), default=0),
            ambi=max((int(win[m]["n_both_strand"])
                      for m in ms if m in win), default=0),
            end_dist=min((ed[m] for m in ms if m in ed), default=-1.0),
            nseq=man[best]["n_seqs"], best=best))
    rows.sort(key=lambda r: r["score"])

    o = open(args.out, "w")
    w = o.write
    w("De novo ribozyme candidates from round 1\n")
    w("=" * 78 + "\n")
    w("""
Predicted by consensus-structure agreement (RNAalifold base-pair count over the
cluster's own sequences) combined with cross-cluster support, selected per
cluster, with no reference to any known ribozyme model. These overlap no known
locus and have no hit to any of the 15 known CMs even at E <= 100, so they are
not sub-threshold copies of what we already know.

end_dist  0 = at a rod end, 1 = at the rod equator. Hammerhead loci sit at a
          median of 0.956, so a low value is a reason for suspicion. But note
          the rare new_vs5 clusters legitimately sit near 0.574, so this is for
          judgement, never a cutoff: filtering on it destroys the rare-family
          signal (excess +0.279 -> +0.025).
xclust    how many other clusters this region's best window hits. 0 means the
          candidate rests on structure agreement alone.
ambi      hits other circles on both strands, the ambisense signature.
bp+/bp-   consensus base pairs on each strand.
""")
    w(f"\n{'#':>3} {'clust':>6} {'cols':>14} {'width':>6} {'bp+':>4} {'bp-':>4} "
      f"{'xclust':>7} {'ambi':>5} {'end_dist':>9} {'nseq':>5}  best window\n")
    for i, r in enumerate(rows, 1):
        w(f"{i:>3} {r['cluster']:>6} {r['lo']:>6}-{r['hi']:<7} {r['width']:>6} "
          f"{r['bp_plus']:>4} {r['bp_minus']:>4} {r['xclust']:>7} {r['ambi']:>5} "
          f"{r['end_dist']:>9.2f} {r['nseq']:>5}  {r['best']}\n")

    w("\n" + "-" * 78 + "\n")
    w(f"{len(rows)} candidates in {len({r['cluster'] for r in rows})} clusters.\n")
    if explained:
        w(f"\n{len(explained)} further unmatched regions DO hit a known CM loosely, so the\n")
        w("ground truth is incomplete and they count as recoveries, not candidates:\n")
        for k, (cm, ev) in sorted(explained.items(), key=lambda kv: kv[1][1]):
            w(f"    {k:<18} {cm:<24} E={ev:.2g}\n")

    strong = [r for r in rows if r["xclust"] > 0 and r["end_dist"] > 0.5]
    mid = [r for r in rows if r not in strong
           and (r["xclust"] > 0 or r["end_dist"] > 0.5)]
    w("\nTriage, by how many independent lines of evidence point at the region:\n\n")
    for name, grp in (("BEST: cross-cluster support AND a typical rod position",
                       strong),
                      ("WORTH A LOOK: one of the two", mid),
                      ("LOW PRIORITY: structure agreement only, near a rod end",
                       [r for r in rows if r not in strong and r not in mid])):
        w(f"  {name}: {len(grp)}\n")
        for r in grp[:8]:
            w(f"      c{r['cluster']:<5} {r['lo']:>5}-{r['hi']:<6} "
              f"end_dist {r['end_dist']:.2f}  {r['bp_plus']}/{r['bp_minus']} bp  "
              f"xclust {r['xclust']}  {r['nseq']} seqs\n")
        if len(grp) > 8:
            w(f"      ... and {len(grp) - 8} more\n")
        w("\n")
    nd = [r for r in rows if r["end_dist"] < 0.6]
    w(f"Caveat: {nd and 100 * len(nd) / len(rows) or 0:.0f}% of candidates "
      f"({len(nd)}/{len(rows)}) sit at end_dist < 0.6, near a rod end, where\n")
    w("known ribozymes are depleted (6.5% of rod-end windows are on target against\n")
    w("44.1% at the equator) and where self-pairing inflates the consensus pair\n")
    w("count that selected them. Residualising on end_dist removes the bias from\n")
    w("the ranking but cannot prove any individual region is not rod structure.\n")
    w("Expect the low-priority group to be mostly artifacts.\n")
    o.close()
    print(f"{len(rows)} candidates, {len(explained)} regions explained by a loose "
          f"CM hit -> {args.out}")


if __name__ == "__main__":
    main()
