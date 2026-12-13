#!/usr/bin/env python3
"""Python reference for vleness: flatness, pct_bulge and the LLR score.

flatness comes from rod_ends() and pct_bulge from
extract_circular_rna_features(); S = LLR(flatness) + LLR(pct_bulge) uses the
same table as vleness/vleness.cpp, which py/rbz_flatness_bulge_score.py
--emit-table produced. bash/validate_vleness.bash compares vleness with this.

As a script: vleness_reference.py LABEL DOT_BRACKET prints one output row.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dotbracket_circular_features import extract_circular_rna_features  # noqa: E402
from rbz_window_rod_geometry import pair_table, rod_ends                # noqa: E402
from rbz_flatness_bulge_score import F_EDGES, B_EDGES, binof            # noqa: E402

F_LLR = [2.290, 3.798, 4.675, 3.207, 3.144, 2.777, 1.694, -0.520, -0.680, -0.515]
B_LLR = [0.707, 0.746, 0.384, -0.426, -0.779, -0.985, 0.234, 1.735, 2.658, 4.487]

HEADER = "label\tlength\tflatness\tpct_bulge\tS"


def ref_row(label, db):
    e = rod_ends(pair_table(db), len(db))
    flat = 1.0 if e is None else e[3]
    pct = extract_circular_rna_features(db)["pct_bulge"]
    score = F_LLR[binof(flat, F_EDGES)] + B_LLR[binof(pct, B_EDGES)]
    return "%s\t%d\t%.4f\t%.1f\t%.4f" % (label, len(db), flat, pct, score)


if __name__ == "__main__":
    print(ref_row(sys.argv[1], sys.argv[2]))
