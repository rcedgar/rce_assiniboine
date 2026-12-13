#!/usr/bin/env python3
"""Python reference for vleness: flatness, pct_bulge and the calibrated score.

flatness comes from rod_ends() and pct_bulge from
extract_circular_rna_features(); S = a * (LLR(flatness) + LLR(pct_bulge)) + b
uses the same per-length-bin tables as vleness/vleness.cpp, which
bash/fit_vleness_by_length.bash produced. bash/validate_vleness.bash compares
vleness with this.

As a script: vleness_reference.py LABEL DOT_BRACKET prints one output row.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dotbracket_circular_features import extract_circular_rna_features  # noqa: E402
from rbz_window_rod_geometry import pair_table, rod_ends                # noqa: E402
from rbz_flatness_bulge_score import F_EDGES, B_EDGES, binof            # noqa: E402

# Generated into fit_vleness_by_length/vleness_tables.py.inc.
LEN_BIN_MAX = [399, 900, 1500, 3000, 1000000000]
SCALE = [0.635, 0.628, 0.552, 0.615, 0.622]
OFFSET = [-7.438, -4.178, -3.695, -4.140, -2.866]
F_LLR = [
    [-1.885, 2.217, 2.201, 1.141, 1.144, 0.686, 0.389, -0.260, -0.390, -0.061],  # <400
    [-0.881, 4.231, 4.392, 3.164, 2.477, 2.602, 1.231, -0.404, -0.805, -0.292],  # 400-900
    [1.093, 2.014, 2.235, 2.572, 2.470, 2.948, 2.800, 0.342, -0.934, -0.302],  # 901-1500
    [2.843, 4.110, 4.749, 3.571, 3.307, 3.120, 2.407, 0.605, -0.455, 0.110],  # 1501-3000
    [2.150, 5.369, 6.500, 5.929, 6.000, 5.389, 4.165, 3.204, -1.447, -1.906],  # >3000
]
B_LLR = [
    [-0.496, 0.113, -0.027, 0.067, -0.163, -0.573, -0.114, 0.597, 1.418, 2.884],  # <400
    [-1.673, -0.017, -0.042, -0.518, -0.834, -0.782, 0.655, 2.521, 4.153, 4.768],  # 400-900
    [-2.257, -1.184, -0.457, -0.240, -0.743, -0.484, 1.647, 2.614, 2.696, 2.732],  # 901-1500
    [-1.003, -1.821, 0.061, 0.689, -0.638, -0.452, 2.353, 3.740, 3.662, 3.651],  # 1501-3000
    [0.501, -2.950, -2.650, -1.214, -1.903, 1.032, 5.411, 4.705, 5.234, 5.264],  # >3000
]


HEADER = "label\tlength\tflatness\tpct_bulge\tS"


def ref_row(label, db):
    e = rod_ends(pair_table(db), len(db))
    flat = 1.0 if e is None else e[3]
    pct = extract_circular_rna_features(db)["pct_bulge"]
    k = next((i for i, m in enumerate(LEN_BIN_MAX) if len(db) <= m),
             len(LEN_BIN_MAX) - 1)
    llr = F_LLR[k][binof(flat, F_EDGES)] + B_LLR[k][binof(pct, B_EDGES)]
    score = SCALE[k] * llr + OFFSET[k]
    return "%s\t%d\t%.4f\t%.1f\t%.4f" % (label, len(db), flat, pct, score)


if __name__ == "__main__":
    print(ref_row(sys.argv[1], sys.argv[2]))
