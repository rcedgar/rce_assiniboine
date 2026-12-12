#!/usr/bin/env python3
"""Write each sequence twice, head to tail, so that a circular sequence can be
searched linearly without losing a hit that crosses its origin.

A hit of the doubled sequence belongs to the circle once: keep the hits that
start in the first copy, i.e. whose first position is at most the original
length. See py/cluster_ribozyme_gff.py, which applies that rule.

    python3 double_fasta.py in.fa out.fa
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fasta import ReadSeqsDict, WriteSeq


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    in_fa, out_fa = sys.argv[1:3]
    seqs = ReadSeqsDict(in_fa)
    with open(out_fa, "w") as f:
        for label, seq in seqs.items():
            WriteSeq(f, seq + seq, label.split()[0])
    print(f"{out_fa}: {len(seqs)} sequences, doubled")


if __name__ == "__main__":
    main()
