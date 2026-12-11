"""Shared code for the rod structure of an MSA of circular sequences.

Reads an MSA and the RNAfold structures of its sequences, and reduces them to the
consensus pairing between alignment columns: which columns pair with which in most
sequences, and the blocks of consecutive columns that pair with a block elsewhere,
i.e. the arms of the rod. Used by visualize_msa_and_gff.py to draw the pairing, and
by rod_window_cm_search.py to cut the rod into windows.

Also chooses the reference sequence that the MSA is projected onto, see
choose_reference().
"""

import sys
from collections import Counter

import numpy as np

from fasta import ReadSeqsOnSeq

WINDOW = 8          # columns with consensus pairing


def choose_reference(is_gap, majority_pct=50):
    """Row to project the MSA onto: fewest gaps in the columns where at least
    majority_pct of the sequences have a letter, then fewest letters hidden"""
    n_letters = (~is_gap).sum(axis=0)
    majority = 100 * n_letters >= majority_pct * is_gap.shape[0]
    missed = is_gap[:, majority].sum(axis=1)
    hidden = is_gap @ n_letters          # letters of all sequences in its gap columns
    return int(min(range(is_gap.shape[0]), key=lambda row: (missed[row], hidden[row])))



def read_msa(path):
    """[(acc, seq)]"""
    msa = []
    ReadSeqsOnSeq(path, lambda label, seq: msa.append((label.split()[0], seq)))
    if not msa:
        sys.exit(f"{path}: no sequences")
    n_cols = len(msa[0][1])
    for acc, seq in msa:
        if len(seq) != n_cols:
            sys.exit(f"{path}: {acc} has {len(seq)} columns, expected {n_cols}")
    return msa



def read_rnafold(path):
    """acc -> (seq, dot-bracket)"""
    folds = {}
    acc = seq = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                acc = line[1:].split()[0]
                seq = None
            elif line and acc is not None:
                if seq is None:
                    seq = line
                elif acc not in folds:      # first structure is the MFE
                    folds[acc] = (seq, line.split()[0])
    return folds



def get_consensus_partners(msa, folds, keep, min_pct):
    """[(column, partner)] for columns with consensus, partner is None if unpaired.
    Columns are numbered as shown, i.e. counting only those in keep."""
    shown = np.where(keep, np.cumsum(keep) - 1, -1)
    n_unpaired = Counter()
    n_paired = Counter()
    for acc, seq in msa:
        if acc not in folds:
            sys.exit(f"--rnafold: {acc} not found")
        fold_seq, ss = folds[acc]
        cols = [shown[i] for i, c in enumerate(seq) if c not in "-."]
        ungapped = seq.replace("-", "").replace(".", "")
        if (fold_seq.upper().replace("T", "U") != ungapped.upper().replace("T", "U")
                or len(ss) != len(cols)):
            sys.exit(f"--rnafold: sequence of {acc} is not the same as in the MSA")
        stack = []
        for pos, c in enumerate(ss):
            if c == "(":
                stack.append(pos)
            elif c == ")":
                if not stack:
                    sys.exit(f"--rnafold: unbalanced structure for {acc}")
                i, j = cols[stack.pop()], cols[pos]
                if i >= 0 and j >= 0:
                    n_paired[i, j] += 1
            elif cols[pos] >= 0:
                n_unpaired[cols[pos]] += 1
        if stack:
            sys.exit(f"--rnafold: unbalanced structure for {acc}")

    best = {col: (n, None) for col, n in n_unpaired.items()}
    for (i, j), n in n_paired.items():
        for col, partner in ((i, j), (j, i)):
            if n > best.get(col, (0, None))[0]:
                best[col] = (n, partner)
    return [(int(col), None if best[col][1] is None else int(best[col][1]))
            for col in sorted(best) if 100 * best[col][0] >= min_pct * len(msa)]



def get_paired_series(partners, min_pct):
    """Each series is a sorted list of pairs (i, j), i < j, of column numbers."""
    index = {col: k for k, (col, _) in enumerate(partners)}
    # Partner of each consensus column, in the numbering without ignored columns.
    # Both columns of a pair must agree, which is always so if consensus is > 50%
    mate = [index[p] if p in index and partners[index[p]][1] == col else None
            for col, p in partners]

    parent = {}     # union-find of pairs in the same series

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for k in range(len(mate) - WINDOW + 1):
        members = [x for x in range(k, k + WINDOW)
                   if mate[x] is not None and not k <= mate[x] < k + WINDOW]
        # Best partner window, they can start at any of the partners
        in_window = max(([x for x in members if 0 <= mate[x] - mate[first] < WINDOW]
                         for first in members), key=len, default=[])
        if 100 * len(in_window) <= min_pct * WINDOW:
            continue
        pairs = [(min(x, mate[x]), max(x, mate[x])) for x in in_window]
        for pair in pairs:
            parent.setdefault(pair, pair)
            parent[find(pair)] = find(pairs[0])

    series = {}
    for pair in sorted(parent):
        series.setdefault(find(pair), []).append(
            (partners[pair[0]][0], partners[pair[1]][0]))
    return sorted(series.values())



def get_block_arms(series):
    """((first, last), (first, last)) columns of the two sides of each block"""
    # pairs is sorted and nested, so i increases and j decreases
    return [((pairs[0][0], pairs[-1][0]), (pairs[-1][1], pairs[0][1])) for pairs in series]
