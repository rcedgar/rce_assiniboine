#!/usr/bin/env python3
"""Round 1 of the de novo cascade: a dense window grid over every cluster MSA.

For each cluster alignment this writes one Stockholm file holding every window as
a separate alignment, named w{W}_o{offset}, so that one hmmbuild call per cluster
produces every window's profile HMM. Windows are measured in consensus columns
(fewer than half gaps), so a window's width is about its width in nucleotides.

No pairing filter is applied. The filter in py/rod_window_cm_search.py selects
windows that are consensus rod paired, which is biased against ribozymes: a
ribozyme is a local fold competing with the rod for the same nucleotides, and on
the known cases that filter missed 2 of 5 outright.

The manifest also carries the answer, for scoring only, never for selection: a
window is on_target when the median over the cluster's annotated sequences of the
best fraction of a known ribozyme it covers is at least --min-cover.

    python3 rbz_window_grid.py --clusters DIR --ribozymes ribozymes.tsv \\
        --outdir DIR --windows 50,75,100,150,200
"""

import argparse
import os
import sys
from collections import defaultdict

GAPS = set("-.~")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--clusters", required=True,
                   help="directory of clusterN.afa and clusterN.fna")
    p.add_argument("--ribozymes", required=True, help="ribozymes.tsv")
    p.add_argument("--outdir", required=True)
    p.add_argument("--windows", default="50,75,100,150,200")
    p.add_argument("--step-frac", type=float, default=0.25,
                   help="step as a fraction of the window (default 0.25)")
    p.add_argument("--symfrac", type=float, default=0.5)
    p.add_argument("--merge-gap", type=int, default=15,
                   help="merge ribozyme column runs separated by at most this "
                        "many columns (default 15)")
    p.add_argument("--min-cover", type=float, default=0.5,
                   help="fraction of a ribozyme a window must cover to count as "
                        "on target (default 0.5)")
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
        elif line:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return names, seqs


def read_ribozymes(path):
    """cluster -> acc -> [(positions set, cm, strand)]"""
    out = defaultdict(lambda: defaultdict(list))
    header = None
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if header is None:
            header = f
            continue
        r = dict(zip(header, f))
        out[r["cluster"]][r["acc"]].append(
            (int(r["start"]), int(r["end"]), r["cm"], r["strand"]))
    return out


def span_positions(start, end, length):
    """0-based positions of a 1-based inclusive span that may wrap the origin"""
    if start <= end:
        return set(range(start - 1, end))
    return set(range(start - 1, length)) | set(range(0, end))


def col_maps(seqs):
    """for each sequence, colmap[col] = its 0-based ungapped index, or -1"""
    maps = []
    for s in seqs:
        m, k = [], 0
        for c in s:
            if c in GAPS:
                m.append(-1)
            else:
                m.append(k)
                k += 1
        maps.append(m)
    return maps


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    rbz = read_ribozymes(args.ribozymes)
    sizes = [int(x) for x in args.windows.split(",")]

    loci = open(os.path.join(args.outdir, "rbz_loci.tsv"), "w")
    print("cluster", "locus", "col_lo", "col_hi", "occupancy", "cms",
          sep="\t", file=loci)
    n_loci = 0
    man = open(os.path.join(args.outdir, "manifest.tsv"), "w")
    print("cluster", "model", "window", "offset", "col_lo", "col_hi", "n_seqs",
          "n_annot", "cover", "on_target", "cms", "n_cmpos", "frac_cmpos",
          sep="\t", file=man)

    n_models = n_on = 0
    clusters = sorted(
        (f for f in os.listdir(args.clusters) if f.endswith(".afa")),
        key=lambda f: int(f[7:-4]))
    for fn in clusters:
        cn = fn[7:-4]
        names, seqs = read_fasta(os.path.join(args.clusters, fn))
        if not seqs:
            continue
        alen = len(seqs[0])
        nseq = len(seqs)
        cons = [i for i in range(alen)
                if sum(s[i] in GAPS for s in seqs) < args.symfrac * nseq]
        maps = col_maps(seqs)
        lengths = [sum(1 for c in s if c not in GAPS) for s in seqs]

        # ribozyme positions per sequence, in that sequence's own coordinates
        annot = {}
        for i, nm in enumerate(names):
            hits = rbz.get(cn, {}).get(nm, [])
            if hits:
                annot[i] = [(span_positions(a, b, lengths[i]), cm)
                            for a, b, cm, st in hits]

        # Known ribozyme loci in alignment-column space: a column is occupied
        # when at least half the annotated sequences have a ribozyme there, and
        # a locus is a maximal run of occupied columns. This is the unit the
        # pipeline is scored on, because 23% of windows cover a ribozyme by
        # chance and window-level precision is therefore not interpretable.
        occ = [0] * alen
        cm_at = [set() for _ in range(alen)]
        for i in annot:
            for rpos, cm in annot[i]:
                for c in range(alen):
                    if maps[i][c] >= 0 and maps[i][c] in rpos:
                        occ[c] += 1
                        cm_at[c].add(cm)
        # Occupancy dips at indel columns inside a single ribozyme, so runs are
        # merged across short gaps; without this one hammerhead is reported as
        # three loci 2-25 columns wide.
        thr = 0.5 * max(1, len(annot))
        runs = []
        c = 0
        while c < alen:
            if occ[c] >= thr:
                lo2 = c
                while c < alen and occ[c] >= thr:
                    c += 1
                runs.append([lo2, c - 1])
            else:
                c += 1
        merged = []
        for r in runs:
            if merged and r[0] - merged[-1][1] - 1 <= args.merge_gap:
                merged[-1][1] = r[1]
            else:
                merged.append(r)
        for lo2, hi2 in merged:
            n_loci += 1
            cms_here = set()
            for k in range(lo2, hi2 + 1):
                cms_here |= cm_at[k]
            print(cn, f"c{cn}_L{n_loci}", lo2, hi2,
                  f"{max(occ[lo2:hi2 + 1]) / max(1, len(annot)):.2f}",
                  ",".join(sorted(cms_here)), sep="\t", file=loci)

        sto = open(os.path.join(args.outdir, f"cluster{cn}.sto"), "w")
        for w in sizes:
            if w > len(cons):
                continue
            step = max(1, int(round(w * args.step_frac)))
            for off in range(0, len(cons) - w + 1, step):
                lo, hi = cons[off], cons[off + w - 1]
                model = f"c{cn}_w{w:03d}_o{off:04d}"

                rows = []

                row_idx = []
                for ri, (nm, s) in enumerate(zip(names, seqs)):
                    sub = s[lo:hi + 1]
                    if sum(1 for c in sub if c not in GAPS) >= 0.5 * w:
                        rows.append((nm, sub))
                        row_idx.append(ri)
                if len(rows) < 4:
                    continue

                # scoring only: how much of a known ribozyme this window covers
                covers, cms = [], set()
                for i in annot:
                    pos = {maps[i][c] for c in range(lo, hi + 1)
                           if maps[i][c] >= 0}
                    best, bcm = 0.0, ""
                    for rpos, cm in annot[i]:
                        f = len(pos & rpos) / max(1, len(rpos))
                        if f > best:
                            best, bcm = f, cm
                    covers.append(best)
                    if best >= args.min_cover:
                        cms.add(bcm)
                covers.sort()
                cover = covers[len(covers) // 2] if covers else 0.0
                on = "yes" if cover >= args.min_cover else "no"

                # How many of the sequences IN THIS WINDOW carry any CM hit
                # overlapping it. occupancy in rbz_loci.tsv divides by the
                # annotated count and so says nothing about the CM-negative
                # members, which are exactly the ones of interest: in a window
                # where some members are CM-positive and others are not, the
                # negatives may be diverged variants the model fails to hit.
                # Such a window is unusable as background AND unusable as a
                # clean positive, so it is flagged rather than counted.
                n_cmpos = 0
                for ri2 in row_idx:
                    if ri2 not in annot:
                        continue
                    pos = {maps[ri2][c] for c in range(lo, hi + 1)
                           if maps[ri2][c] >= 0}
                    if any(pos & rpos for rpos, _ in annot[ri2]):
                        n_cmpos += 1
                frac_cmpos = n_cmpos / max(1, len(rows))
                n_on += on == "yes"
                n_models += 1

                print(f"# STOCKHOLM 1.0", file=sto)
                print(f"#=GF ID {model}\n", file=sto)
                width = max(len(n) for n, _ in rows) + 2
                for nm, sub in rows:
                    print(f"{nm:<{width}}{sub}", file=sto)
                print("//", file=sto)

                print(cn, model, w, off, lo, hi, len(rows), len(annot),
                      f"{cover:.3f}", on, ",".join(sorted(cms)),
                      n_cmpos, f"{frac_cmpos:.3f}",
                      sep="\t", file=man)
        sto.close()
    man.close()
    loci.close()
    print(f"{n_loci} known ribozyme loci in column space")
    print(f"{len(clusters)} clusters, {n_models} windows, "
          f"{n_on} on target ({100.0 * n_on / max(1, n_models):.1f}%)")


if __name__ == "__main__":
    main()
