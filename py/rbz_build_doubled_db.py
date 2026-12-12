#!/usr/bin/env python3
"""Build the doubled search database for the window grid's cross-cluster search.

Every cluster member goes in once, ungapped and concatenated with itself, under
the name c<cluster>|<accession>. Doubling means a window profile whose match
crosses the rotation origin is still found, and the cluster number in the name
is what lets rbz_window_grid_score.py tell a hit in another cluster from a hit
in the window's own cluster.

This existed only as an ad hoc command before, which left the dez grid's
database unreproducible. The same script now builds it for the dez clusters and
for each background replicate, so the two are comparable by construction.
"""

import argparse
import glob
import os
import re

GAPS = set("-.~")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--clusters", required=True,
                   help="directory of cluster*.afa (or cluster*.fna)")
    p.add_argument("--out", required=True)
    p.add_argument("--single", action="store_true",
                   help="write each sequence once instead of doubled")
    return p.parse_args()


def main():
    args = parse_args()
    files = sorted(glob.glob(os.path.join(args.clusters, "cluster*.afa")))
    if not files:
        files = sorted(glob.glob(os.path.join(args.clusters, "cluster*.fna")))
    if not files:
        raise SystemExit(f"no cluster files in {args.clusters}")

    n_seq = 0
    with open(args.out, "w") as out:
        for path in files:
            m = re.search(r"cluster(\d+)", os.path.basename(path))
            cn = m.group(1) if m else "0"
            name, chunks = None, []

            def flush():
                nonlocal n_seq
                if name is None:
                    return
                s = "".join(chunks)
                s = "".join(c for c in s if c not in GAPS)
                if not s:
                    return
                body = s if args.single else s + s
                print(f">c{cn}|{name}", file=out)
                for i in range(0, len(body), 60):
                    print(body[i:i + 60], file=out)
                n_seq += 1

            for line in open(path):
                line = line.rstrip("\n")
                if line.startswith(">"):
                    flush()
                    name = line[1:].split()[0]
                    chunks = []
                elif line:
                    chunks.append(line.strip())
            flush()

    print(f"{len(files)} clusters, {n_seq} sequences -> {args.out}")


if __name__ == "__main__":
    main()
