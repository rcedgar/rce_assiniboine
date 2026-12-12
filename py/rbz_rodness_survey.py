#!/usr/bin/env python3
"""How many ROD clusters are as rod-like as the dez families?

Every rod-geometry question is currently blocked by the background: its
circles are far less rod-like than dez's (median rodness 0.248 against 0.066,
1 of 258 families inside dez's range), so no rodness-matched subset can be
carved from it. Before building a matched background it is worth knowing
whether one EXISTS, and how much of the ROD set has to be screened to get it.

This samples clusters of size >= MIN_SIZE from the full ROD set, folds a few
sequences of each, and reports the per-cluster median rodness, the yield at
dez-matched thresholds, and what that implies for a background of a given
size. rodness is 0 for a perfect rod, computed exactly as in
py/rbz_window_rod_geometry.py, which this imports so the two cannot drift.
"""

import argparse
import os
import random
import statistics
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_window_rod_geometry import pair_table, rod_ends    # noqa: E402

GAPS = set("-.~")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--fasta", required=True, help="the ROD rotated FASTA")
    p.add_argument("--clusters-tsv", required=True,
                   help="label -> cluster table from step 1")
    p.add_argument("--n-clusters", type=int, default=2000)
    p.add_argument("--seqs-per", type=int, default=4)
    p.add_argument("--min-size", type=int, default=8)
    p.add_argument("--min-len", type=int, default=250)
    p.add_argument("--max-len", type=int, default=1500)
    p.add_argument("--rnafold", default=os.path.expanduser(
        "~/miniconda3/envs/std/bin/RNAfold"))
    p.add_argument("--jobs", type=int, default=32)
    p.add_argument("--seed", type=int, default=3)
    p.add_argument("--only", default=None,
                   help="file of cluster ids; survey just these. Used to "
                        "re-measure apparently rod-like clusters with more "
                        "sequences, since a median over few members is noisy "
                        "and inflates the low tail.")
    p.add_argument("--out", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    rng = random.Random(args.seed)

    # which clusters are big enough, and which labels belong to them
    size, of = {}, {}
    with open(args.clusters_tsv) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            c = f[1]
            of[f[0]] = c
            size[c] = max(size.get(c, 0), int(f[3]) if f[3].isdigit() else 0)
    big = [c for c, s in size.items() if s >= args.min_size]
    print(f"{len(size):,} clusters, {len(big):,} of size >= {args.min_size}",
          flush=True)
    if args.only:
        want_ids = {l.split()[0] for l in open(args.only) if l.strip()}
        pick = set(c for c in big if c in want_ids)
    else:
        pick = set(rng.sample(big, min(args.n_clusters, len(big))))
    print(f"sampling {len(pick):,} of them", flush=True)

    # one streaming pass, keeping a few sequences per sampled cluster
    want, name, buf, n = {}, None, [], 0
    def keep(nm, seq):
        c = of.get(nm)
        if c is None or c not in pick:
            return
        if not (args.min_len <= len(seq) <= args.max_len):
            return
        v = want.setdefault(c, [])
        if len(v) < args.seqs_per:
            v.append(seq)
    with open(args.fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    keep(name, "".join(buf))
                name = line[1:].split()[0]
                buf = []
                n += 1
                if n % 2000000 == 0:
                    print(f"  scanned {n:,} sequences", flush=True)
            else:
                buf.append(line.strip())
    if name is not None:
        keep(name, "".join(buf))
    want = {c: v for c, v in want.items() if len(v) >= 2}
    print(f"extracted sequences for {len(want):,} clusters", flush=True)

    # fold everything in one batched call per chunk
    items = [(c, s) for c, v in want.items() for s in v]
    rod = {}
    CH = 500
    for i in range(0, len(items), CH):
        chunk = items[i:i + CH]
        inp = "".join(f">{k}\n{s}\n" for k, (_, s) in enumerate(chunk))
        out = subprocess.run([args.rnafold, "--noPS", f"-j{args.jobs}"],
                             input=inp, capture_output=True, text=True)
        lines = [l for l in out.stdout.split("\n") if l]
        for k in range(0, len(lines) - 2, 3):
            idx = int(lines[k][1:])
            ss = lines[k + 2].split()[0]
            c, s = chunk[idx]
            if len(ss) != len(s):
                continue
            e = rod_ends(pair_table(ss), len(s))
            if e:
                rod.setdefault(c, []).append(e[3])
        if (i // CH) % 10 == 0:
            print(f"  folded {i + len(chunk):,}/{len(items):,}", flush=True)

    med = {c: statistics.median(v) for c, v in rod.items() if v}
    v = sorted(med.values())
    n = len(v)
    print(f"\n{n:,} clusters with a rodness estimate")
    print(f"  q1 {v[n // 4]:.3f}   median {v[n // 2]:.3f}   q3 {v[3 * n // 4]:.3f}")
    print(f"\ndez for reference: q1 0.006  median 0.066  q3 0.127")
    print(f"\n{'threshold':>10}{'clusters':>10}{'yield':>9}"
          f"{'  implied from 149,795 size>=8':>32}")
    for t in (0.05, 0.10, 0.13, 0.20, 0.25):
        k = sum(x <= t for x in v)
        print(f"{t:>10.2f}{k:>10,}{k / n:>9.2%}{int(k / n * 149795):>32,}")
    with open(args.out, "w") as fh:
        print("cluster\tmedian_rodness\tn_seqs", file=fh)
        for c in sorted(med, key=lambda x: med[x]):
            print(f"{c}\t{med[c]:.4f}\t{len(rod[c])}", file=fh)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
