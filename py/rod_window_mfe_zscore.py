#!/usr/bin/env python3
"""Fold each window of the rod on its own and ask whether it folds better than its
own composition explains: the MFE Z-score of the unwound window.

This is the control that rod complementarity cannot produce. A window of a rod is
paired to its partner arm, not to itself, so taken out of the rod it should fold no
better than a shuffle of itself. A window that holds a real local structure, a
ribozyme for instance, folds much better.

Both strands are folded, separately. Folding is not symmetric under reverse
complement, and a ribozyme belongs to one strand: HDV has one on each.

For each window in the run's windows.tsv, up to --sequences of the sequences are
cut out of the MSA, ungapped, and folded with RNAfold, and so are --shuffles
dinucleotide shuffles of each (esl-shuffle -d, which keeps base and dinucleotide
composition). Each sequence gets its own Z, (its MFE - the mean MFE of its own
shuffles) / the sd of its own shuffles, and the window's Z is the mean over
sequences, so a negative Z means the windows fold better than their composition
explains. Keeping each sequence's Z separate takes the spread between sequences,
which is large and uninteresting, out of the denominator.

Writes mfe_zscore.tsv to the run directory.
"""

import argparse
import csv
import os
import statistics
import subprocess
import sys

import numpy as np

from msa_pairing import choose_reference, read_msa

COMPLEMENT = str.maketrans("ACGU", "UGCA")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", required=True, help="directory written by the search")
    p.add_argument("--msa", required=True)
    p.add_argument("--sequences", type=int, default=100,
                   help="sequences folded per window (default 100)")
    p.add_argument("--shuffles", type=int, default=20,
                   help="shuffles of each sequence (default 20)")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--keep-shuffles", action="store_true",
                   help="keep the shuffled sequences, for checking")
    return p.parse_args()


def fold(seqs):
    """the RNAfold MFE of each sequence"""
    text = "".join(f">s{i}\n{s}\n" for i, s in enumerate(seqs))
    out = subprocess.run(["RNAfold", "--noPS"], input=text, capture_output=True,
                         text=True)
    if out.returncode:
        sys.exit("RNAfold failed\n" + out.stderr)
    mfe = [float(line[line.rindex("(") + 1:-1])
           for line in out.stdout.split("\n") if line.endswith(")")]
    return mfe


def main():
    args = parse_args()
    msa = read_msa(args.msa)
    is_gap = np.array([[c in "-." for c in seq] for _, seq in msa])
    keep = ~is_gap[choose_reference(is_gap)]
    letters = np.array([list(seq.upper().replace("T", "U")) for _, seq in msa])
    letters = letters[:, keep]

    path = os.path.join(args.run, "windows.tsv")
    with open(path) as f:
        windows = list(csv.DictReader(f, delimiter="\t"))
    out = os.path.join(args.run, "mfe_zscore.tsv")
    with open(out, "w") as f:
        f.write("window\tsequences\tmfe_plus\tshuffled_plus\tz_plus\t"
                "z_plus_se\tmfe_minus\tshuffled_minus\tz_minus\tz_minus_se\n")
        for w in windows:
            start, end = int(w["start"]) - 1, int(w["end"])
            seqs = ["".join(letters[row, start:end]).replace("-", "")
                    for row in range(len(msa))]
            seqs = [s for s in seqs if len(s) >= 0.8 * (end - start)]
            seqs = seqs[:args.sequences]
            text_line = f"{w['window']} {w['start']}-{w['end']}:"
            values = []
            for strand in "+-":
                use = (seqs if strand == "+"
                       else [s.translate(COMPLEMENT)[::-1] for s in seqs])
                real = fold(use)
                tmp = os.path.join(args.run, "cm",
                                   f"{w['window']}.shuffle{strand}.fa")
                with open(tmp, "w") as g:
                    for i, s in enumerate(use):
                        g.write(f">s{i}\n{s}\n")
                shuffle = subprocess.run(
                    ["esl-shuffle", "-d", "-N", str(args.shuffles), "--seed",
                     str(args.seed), tmp], capture_output=True, text=True)
                if shuffle.returncode:
                    sys.exit("esl-shuffle failed\n" + shuffle.stderr)
                records = []                   # esl-shuffle wraps long lines
                for line in shuffle.stdout.split("\n"):
                    if line.startswith(">"):
                        records.append("")
                    elif line and records:
                        records[-1] += line.strip()
                shuffled = fold(records)
                if not args.keep_shuffles:
                    os.remove(tmp)
                if len(shuffled) != len(use) * args.shuffles:
                    sys.exit(f"{w['window']}: esl-shuffle returned "
                             f"{len(shuffled)} sequences, not "
                             f"{len(use) * args.shuffles}")
                zs = []
                for i, mfe in enumerate(real):  # each sequence against its own
                    own = shuffled[i * args.shuffles:(i + 1) * args.shuffles]
                    sd = statistics.stdev(own)
                    if sd > 0:
                        zs.append((mfe - statistics.mean(own)) / sd)
                z = statistics.mean(zs)
                se = statistics.stdev(zs) / len(zs) ** 0.5
                values += [statistics.mean(real), statistics.mean(shuffled), z, se]
                text_line += (f"  {strand} MFE {statistics.mean(real):7.2f} "
                              f"shuffled {statistics.mean(shuffled):7.2f} "
                              f"Z {z:6.2f} +-{se:4.2f}")
            f.write(f"{w['window']}\t{len(seqs)}\t"
                    + "\t".join(f"{v:.2f}" for v in values) + "\n")
            print(text_line, flush=True)
    print(out)


if __name__ == "__main__":
    main()
