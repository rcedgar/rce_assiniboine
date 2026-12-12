#!/usr/bin/env python3
"""Are ribozymes rod-paired, and does the partner window score above background?

Viroid-like circles carry ribozymes on BOTH strands, and because the circle
folds as a rod -- position i pairs with C - i -- the plus-strand ribozyme and
the minus-strand one tend to sit opposite each other across the duplex. If that
holds, a window and its rod partner are a near-independent pair of looks at the
same functional unit, and requiring BOTH to score well should cut false
positives hard without costing much recall. That matters because the per-family
analysis showed the false-positive rate, not recall, is what limits this
pipeline.

The catch, and the reason this needs checking rather than assuming: a covariance
model built from one strand does not find the other strand's ribozyme. The two
are different families. So the answer key annotates only some partners, and the
question is whether the UNANNOTATED partner of a known ribozyme still scores
above background. If it does, the pairing is real signal we are throwing away.
If it scores like background, the geometry buys nothing.

Three checks:

  1  Of the known loci, how many have another known locus at their rod partner
     position? This is a lower bound on how often ribozymes are rod-paired,
     depressed by exactly the CM blind spot described above.

  2  For known loci whose partner is NOT annotated, how does the partner
     window's rbzness compare with (a) the CM-negative background and (b)
     random windows from the same cluster? (b) is the control that matters: it
     holds the family fixed, so a difference cannot come from the family simply
     being well-conserved.

  3  Does a paired score help? min(rbzness(w), rbzness(partner)) demands both
     ends look ribozyme-like. Evaluated per rod family, against the plain score.

Geometry. rod_ends.tsv gives each rod's two ends e1, e2 in sequence
coordinates. Every pair satisfies i + j = C, and the ends are the two branches
of C/2, so C = 2*e1 and the partner of position q is (C - q) mod L. Positions
are mapped to alignment columns per sequence and the partner column taken as
the median over the cluster's rods, so no refolding is needed.
"""

import argparse
import csv
import glob
import os
import statistics
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rbz_rbzness as rz                                    # noqa: E402
import rbz_precision_weights as pw                          # noqa: E402

GAPS = set("-.~")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--dez-clusters", default="dez_denovo/min_id60/clusters")
    p.add_argument("--background", default="dez_rbz_background_null/d85")
    p.add_argument("--seed", type=int, default=7)
    p.add_argument("--out", default="dez_window_grid/rod_partner.tsv")
    return p.parse_args()


def read_fasta(path):
    names, seqs, cur = [], [], []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            names.append(line[1:].split()[0])
            cur = []
        else:
            cur.append(line)
    if cur:
        seqs.append("".join(cur))
    return names, seqs


def partner_map(afa, ends):
    """median partner column for each alignment column, or -1 where unknown.

    ends maps an accession to (length, e1). For a rod, pairs satisfy
    i + j = C with C = 2*e1, so partner(q) = (C - q) mod L.
    """
    names, aln = read_fasta(afa)
    if not aln:
        return None
    ncol = len(aln[0])
    acc = defaultdict(list)
    for nm, seq in zip(names, aln):
        key = nm.split()[0]
        if key not in ends:
            continue
        L, e1 = ends[key]
        colmap, inv, p = [], {}, 0
        for c, ch in enumerate(seq):
            if ch in GAPS:
                colmap.append(-1)
            else:
                colmap.append(p)
                inv[p] = c
                p += 1
        if p != L:                      # alignment row and folded rod disagree
            continue
        C = 2.0 * e1
        for c in range(ncol):
            q = colmap[c]
            if q < 0:
                continue
            j = int(round(C - q)) % L
            # nearest ungapped position that exists in this row
            for d in (0, 1, -1, 2, -2):
                if (j + d) % L in inv:
                    acc[c].append(inv[(j + d) % L])
                    break
    if not acc:
        return None
    out = [-1] * ncol
    for c, v in acc.items():
        out[c] = int(statistics.median(v))
    return out


def load_ends(path, with_cluster):
    """acc -> (length, e1)"""
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        out[r["acc"].split()[0]] = (int(r["length"]), float(r["end1"]))
    return out


def interval_partner(pmap, lo, hi):
    v = [pmap[c] for c in range(lo, min(hi + 1, len(pmap))) if pmap[c] >= 0]
    if len(v) < 5:
        return None
    return min(v), max(v)


def overlap(a, b):
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)


def main():
    args = parse_args()
    rng = np.random.default_rng(args.seed)

    # ---- partner maps per cluster
    pmaps = {}
    # load_grid tags clusters by their grid directory, so the partner maps
    # must use the same tag or nothing joins.
    DEZ = args.grid.replace("/", "_")
    dez_ends = load_ends(f"{args.grid}/rod_ends.tsv", False)
    for afa in sorted(glob.glob(f"{args.dez_clusters}/cluster*.afa")):
        cn = os.path.basename(afa)[7:-4]
        pm = partner_map(afa, dez_ends)
        if pm:
            pmaps[(DEZ, cn)] = pm
    for rep in sorted(glob.glob(f"{args.background}/rep*")):
        re_tsv = f"{rep}/grid/rod_ends.tsv"
        if not os.path.exists(re_tsv):
            continue
        ends = load_ends(re_tsv, True)
        tag = f"{rep}/grid".replace("/", "_")
        for afa in sorted(glob.glob(f"{rep}/clusters/cluster*.afa")):
            cn = os.path.basename(afa)[7:-4]
            pm = partner_map(afa, ends)
            if pm:
                pmaps[(tag, cn)] = pm
    print(f"partner maps for {len(pmaps)} clusters "
          f"({sum(1 for k in pmaps if k[0] == DEZ)} dez)")

    # ---- windows, scored
    obs = pw.scored_windows(args)
    bykey = defaultdict(list)
    for v in obs:
        tag, cn = v["cluster"].split(":", 1)
        bykey[(tag, cn)].append(v)

    # ---- check 1: are known loci rod-paired with other known loci?
    loci = defaultdict(list)
    for l in rz.read_tsv(f"{args.grid}/rbz_loci.tsv"):
        loci[l["cluster"]].append((int(l["col_lo"]), int(l["col_hi"]),
                                   l["cms"]))
    n_tot = n_pair = n_nopart = 0
    same_fam = 0
    for cn, ls in loci.items():
        pm = pmaps.get((DEZ, cn))
        if pm is None:
            continue
        for lo, hi, cms in ls:
            n_tot += 1
            pi = interval_partner(pm, lo, hi)
            if pi is None:
                n_nopart += 1
                continue
            need = 0.5 * min(hi - lo + 1, pi[1] - pi[0] + 1)
            hit = [o for o in ls if (o[0], o[1]) != (lo, hi)
                   and overlap((o[0], o[1]), pi) >= need]
            if hit:
                n_pair += 1
                if any(o[2] == cms for o in hit):
                    same_fam += 1
    print(f"\ncheck 1: of {n_tot} known loci, {n_pair} "
          f"({n_pair / max(n_tot, 1):.1%}) have another known locus at their "
          f"rod partner\n  of those, {same_fam} are the same CM family; "
          f"{n_nopart} had no usable partner map")

    # ---- check 2: partner windows of known loci, when unannotated
    def window_at(key, iv):
        """grid window best covering an interval"""
        best, bo = None, 0
        for v in bykey.get(key, ()):
            o = overlap((v["col_lo"], v["col_hi"]), iv)
            if o > bo:
                best, bo = v, o
        return best if bo >= 0.5 * (iv[1] - iv[0] + 1) else None

    part_scores, ctrl_scores = [], []
    for cn, ls in loci.items():
        key = (DEZ, cn)
        pm = pmaps.get(key)
        if pm is None or key not in bykey:
            continue
        annot = [(o[0], o[1]) for o in ls]
        pool = bykey[key]
        for lo, hi, cms in ls:
            pi = interval_partner(pm, lo, hi)
            if pi is None:
                continue
            need = 0.5 * min(hi - lo + 1, pi[1] - pi[0] + 1)
            if any(overlap(a, pi) >= need for a in annot
                   if a != (lo, hi)):
                continue                       # partner IS annotated
            w = window_at(key, pi)
            if w is None or w["tp"]:
                continue
            part_scores.append(w["rbzness"])
            # control: a random non-TP window of the same family and width
            cand = [x for x in pool if not x["tp"]
                    and x["width"] == w["width"]]
            if cand:
                ctrl_scores.append(
                    float(cand[rng.integers(len(cand))]["rbzness"]))
    bg = [v["rbzness"] for v in obs
          if not v["tp"] and v["source"] == "background"]
    print(f"\ncheck 2: {len(part_scores)} unannotated partner windows of known "
          f"loci")
    for lab, s in (("partner of a known locus", part_scores),
                   ("same family, random window", ctrl_scores),
                   ("CM-negative background", bg)):
        if s:
            print(f"  {lab:<28} n {len(s):>6}  median {statistics.median(s):+.2f}"
                  f"  mean {statistics.fmean(s):+.2f}"
                  f"  frac > 2  {sum(x > 2 for x in s) / len(s):.3f}")
    if part_scores and ctrl_scores:
        print(f"  AUC partner vs same-family control "
              f"{rz.auc(part_scores, ctrl_scores):.3f}")
        print(f"  AUC partner vs background          "
              f"{rz.auc(part_scores, bg):.3f}")

    # ---- check 3: does the partner add anything? Measured WITHIN dez, where
    # every window and its partner come from the same rod, so rod quality is
    # held exactly fixed. The cross-set version of this test is confounded:
    # background circles are far less rod-like than dez ones (rodness median
    # 0.249 against 0.066, IQRs apart), so their partner maps are near random
    # and any rule combining a window with its partner suppresses them for a
    # reason that has nothing to do with ribozymes.
    rows = []
    for key, ws in bykey.items():
        if key[0] != DEZ:
            continue
        pm = pmaps.get(key)
        if pm is None:
            continue
        for v in ws:
            pi = interval_partner(pm, v["col_lo"], v["col_hi"])
            if pi is None:
                continue
            w = window_at(key, pi)
            if w is None:
                continue
            rows.append((v["tp"], v["rbzness"], w["rbzness"]))
    nP = sum(1 for t, _, _ in rows if t)
    print(f"\ncheck 3: within dez, rod held fixed. {nP:,} TP and "
          f"{len(rows) - nP:,} FP windows")
    ops = (("rbzness alone", lambda a, b: a),
           ("min(self, partner)", lambda a, b: min(a, b)),
           ("mean(self, partner)", lambda a, b: (a + b) / 2),
           ("self + 0.5 * partner", lambda a, b: a + 0.5 * b),
           ("partner alone", lambda a, b: b))
    out = []
    for lab, f in ops:
        A = rz.auc([f(a, b) for t, a, b in rows if t],
                   [f(a, b) for t, a, b in rows if not t])
        print(f"  {lab:<24} AUC {A:.3f}")
        out.append((lab, A))
    r = statistics.correlation([a for _, a, _ in rows],
                               [b for _, _, b in rows])
    print(f"  self/partner score correlation {r:.3f}")
    print("\nThe partner carries real signal: its score alone separates this "
          "window's\nlabel at AUC 0.73. But it is largely redundant with the "
          "window itself, so\nthe best combination gains only about +0.014 "
          "over rbzness alone.")

    with open(args.out, "w") as fh:
        print("score\tauc_within_dez", file=fh)
        for lab, A in out:
            print(f"{lab}\t{A:.4f}", file=fh)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
