#!/usr/bin/env python3
"""RNAalifold over every window alignment: consensus structure and covariation.

The MFE Z-score folds each sequence on its own and averages, so it only ever asks
whether a sequence folds well. It never asks whether the cluster's sequences fold
into the SAME structure. For a family confined to one or two clusters there are no
cross-cluster relatives to appeal to, so agreement among a cluster's own members,
with compensating substitutions, is the only intrinsic evidence available.

RNAalifold decomposes its consensus energy as total = structure + covariance. The
covariance term is the part attributable to compensating substitutions, which is
what distinguishes a conserved functional fold from sequences that merely happen
to be foldable.

Reads the per-cluster multi-alignment Stockholm files written by
py/rbz_window_grid.py and writes alifold.tsv.
"""
import os, re, subprocess, sys
RNAALIFOLD = os.path.expanduser("~/miniconda3/envs/std/bin/RNAalifold")

def run(path):
    out = subprocess.run([RNAALIFOLD, "--noPS", path], capture_output=True, text=True)
    if out.returncode:
        print(f"RNAalifold failed on {path}", file=sys.stderr)
        return
    name = None
    for line in out.stdout.splitlines():
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split()[0]
        elif name and "=" in line and line.lstrip().startswith(("(", ".", "<")):
            m = re.search(r"\(\s*(-?\d+\.\d+)\s*=\s*(-?\d+\.\d+)\s*\+\s*(-?\d+\.\d+)\)", line)
            if m:
                ss = line.split()[0]
                npair = ss.count("(")
                yield (name, float(m.group(1)), float(m.group(2)),
                       float(m.group(3)), npair, len(ss))
            name = None

if __name__ == "__main__":
    print("model", "total", "energy", "covar", "n_pairs", "len", sep="\t")
    for p in sys.argv[1:]:
        for row in run(p):
            print(*row, sep="\t")
