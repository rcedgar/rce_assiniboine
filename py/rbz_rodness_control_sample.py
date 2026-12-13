#!/usr/bin/env python3
"""Sample dez-length ROD sequences by rodness band, as a control for the 41%.

The rod-like, dez-length selection is 41% ribozyme-positive per sequence. Part
of that could be length alone: 400-900 nt is the viroid size range. This draws
equal-sized samples from the same population and the same length band at
several rodness levels, so the rodness contribution can be read off directly.
"""

import argparse
import random


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rodness", required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--per-band", type=int, default=2000)
    p.add_argument("--min-len", type=int, default=400)
    p.add_argument("--max-len", type=int, default=900)
    return p.parse_args()


BANDS = [("0.00-0.13", 0.0, 0.13), ("0.13-0.20", 0.13, 0.20),
         ("0.20-0.30", 0.20, 0.30), ("0.30-0.50", 0.30, 0.50)]


def main():
    args = parse_args()
    pools = {b[0]: [] for b in BANDS}
    with open(args.rodness) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip().split("\t")
            L, r = int(f[2]), float(f[3])
            if not (args.min_len <= L <= args.max_len):
                continue
            for name, lo, hi in BANDS:
                if lo <= r < hi:
                    pools[name].append(f[0])
                    break
    rng = random.Random(11)
    want = {}
    for name, _, _ in BANDS:
        s = rng.sample(pools[name], min(args.per_band, len(pools[name])))
        print(f"{name}: pool {len(pools[name]):,}, sampled {len(s):,}")
        for lab in s:
            want[lab] = name

    n = 0
    with open(args.fasta) as fh, open(args.out, "w") as out:
        lab, seq, keep = None, [], False
        for line in fh:
            if line.startswith(">"):
                if keep and lab:
                    s = "".join(seq)
                    print(f">{want[lab]}|{lab}\n{s}{s}", file=out)
                    n += 1
                lab = line[1:].split()[0]
                keep = lab in want
                seq = []
            elif keep:
                seq.append(line.strip())
        if keep and lab:
            s = "".join(seq)
            print(f">{want[lab]}|{lab}\n{s}{s}", file=out)
            n += 1
    print(f"wrote {n:,} doubled sequences")


if __name__ == "__main__":
    main()
