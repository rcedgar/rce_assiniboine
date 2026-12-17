#!/usr/bin/env python3
"""Rewrite WUSS pseudoknot letters (Aa, Bb, ...) in #=GC SS_cons as separate
#=GC SS_cons_1, SS_cons_2, ... lines using <>, which is what R2R expects.
Input must be single-block (pfam) Stockholm, e.g. from 'esl-reformat pfam'.
Usage: sto_pk_for_r2r.py in.sto out.sto"""
import sys

def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    lines = open(sys.argv[1]).read().splitlines()
    out = []
    for line in lines:
        if not line.startswith("#=GC SS_cons "):
            out.append(line)
            continue
        ss = line.split()[2]
        prefix = line[: line.rindex(ss)]
        letters = sorted({c.upper() for c in ss if c.isalpha()})
        main_ss = "".join("-" if c.isalpha() else c for c in ss)
        out.append(prefix + main_ss)
        for k, L in enumerate(letters, 1):
            pk = "".join("<" if c == L else ">" if c == L.lower() else "." for c in ss)
            tag = "#=GC SS_cons_%d" % k
            out.append(tag.ljust(len(prefix)) + pk)
    with open(sys.argv[2], "w") as f:
        f.write("\n".join(out) + "\n")

main()
