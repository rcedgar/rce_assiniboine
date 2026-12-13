#!/usr/bin/env python3
"""flatness vs pct_bulge at finding ribozymes in real ROD data.

The VLE benchmark uses curated families against curated decoys. Real ROD is a
different distribution, and the practical claim for flatness rests on it: a
400-900 nt circle with flatness <= 0.13 carries a CM-detectable ribozyme 41% of
the time. Whether pct_bulge would do as well on the same data was never tested.

The sample must be UNBIASED. dez_rbz_background_null/rodctrl.fa cannot be
reused: it was drawn stratified by flatness band, which oversamples the extremes
of the variable under test and would inflate flatness's apparent separation.
This draws a uniform random sample from the length band instead.

Both features are computed from the same precomputed dot-bracket, so the
comparison is not confounded by folding differences. The ribozyme label comes
from cmsearch with the answer-key CMs, which play no part in the selection.
"""

import argparse
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_window_rod_geometry import pair_table, rod_ends      # noqa: E402
from dotbracket_circular_features import (                    # noqa: E402
    extract_circular_rna_features)


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--rodness", required=True)
    p.add_argument("--folds", required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--n", type=int, default=30000)
    p.add_argument("--min-len", type=int, default=400)
    p.add_argument("--max-len", type=int, default=900)
    p.add_argument("--out-fa", required=True)
    p.add_argument("--out-tsv", required=True)
    return p.parse_args()


def main():
    args = parse_args()

    pool = []
    with open(args.rodness) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip().split("\t")
            if args.min_len <= int(f[2]) <= args.max_len:
                pool.append(f[0])
    rng = random.Random(23)
    want = set(rng.sample(pool, min(args.n, len(pool))))
    print(f"pool {len(pool):,} in {args.min_len}-{args.max_len} nt, "
          f"sampled {len(want):,} uniformly at random", flush=True)

    # both features from the same dot-bracket
    feat = {}
    with open(args.folds) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4 or f[0] not in want:
                continue
            db = f[3]
            try:
                L = int(f[1])
            except ValueError:
                continue
            if len(db) != L:
                continue
            e = rod_ends(pair_table(db), L)
            if not e:
                continue
            try:
                ft = extract_circular_rna_features(
                    db, max_unpaired_gap=5, train_median_bulge_len=1.0,
                    sequence="")
            except Exception:
                continue
            if "pct_bulge" not in ft:
                continue
            feat[f[0]] = (e[3], float(ft["pct_bulge"]), L)
    print(f"features for {len(feat):,}", flush=True)

    n = 0
    with open(args.fasta) as fh, open(args.out_fa, "w") as out:
        lab, seq, keep = None, [], False
        for line in fh:
            if line.startswith(">"):
                if keep and lab:
                    s = "".join(seq)
                    print(f">{lab}\n{s}{s}", file=out)
                    n += 1
                lab = line[1:].split()[0]
                keep = lab in feat
                seq = []
            elif keep:
                seq.append(line.strip())
        if keep and lab:
            s = "".join(seq)
            print(f">{lab}\n{s}{s}", file=out)
            n += 1
    print(f"wrote {n:,} doubled sequences", flush=True)

    with open(args.out_tsv, "w") as fh:
        print("label\tflatness\tpct_bulge\tlength", file=fh)
        for k, (fl, pb, L) in feat.items():
            print(f"{k}\t{fl:.4f}\t{pb:.3f}\t{L}", file=fh)


if __name__ == "__main__":
    main()
