#!/usr/bin/env python3
"""Box-whisker plot of ungapped sequence length for the .sto alignments in the
current directory, sorted by increasing median. Needs matplotlib (conda env std).

    python plot_length_box_whisker.py
"""

import glob
import os
import statistics
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUTPUT = "length_box_whisker.png"
GAPS = str.maketrans("", "", "-._~")


def read_sto_lengths(path):
    """Ungapped length of each sequence; handles interleaved (wrapped) blocks."""
    lengths = {}
    aln = 0  # names are only unique within one alignment
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line == "//":
                aln += 1
                continue
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            assert len(fields) == 2, f"{path}: bad line: {line[:80]}"
            key = (aln, fields[0])
            lengths[key] = lengths.get(key, 0) + len(fields[1].translate(GAPS))
    return list(lengths.values())


def main():
    data = []
    for path in glob.glob("*.sto"):
        lengths = read_sto_lengths(path)
        if not lengths:
            print(f"WARNING: no sequences in {path}", file=sys.stderr)
            continue
        name = os.path.splitext(os.path.basename(path))[0]
        data.append((statistics.median(lengths), name, lengths))
    if not data:
        sys.exit("No .sto sequences found in current directory")
    data.sort(key=lambda t: t[:2])

    print("name\tseqs\tmin\tmedian\tmax")
    for median, name, lengths in data:
        print(f"{name}\t{len(lengths)}\t{min(lengths)}\t{median:g}\t{max(lengths)}")

    ink, muted, blue = "#0b0b0b", "#898781", "#2a78d6"
    fig, ax = plt.subplots(figsize=(max(6, 0.55 * len(data) + 1.5), 6.5))
    ax.boxplot(
        [t[2] for t in data],
        widths=0.6,
        patch_artist=True,
        boxprops=dict(facecolor="#b7d3f6", edgecolor=blue),
        medianprops=dict(color=ink, linewidth=1.8),
        whiskerprops=dict(color=blue),
        capprops=dict(color=blue),
        flierprops=dict(marker="o", markersize=3, markerfacecolor=blue,
                        markeredgecolor="none", alpha=0.35),
    )
    ax.set_xticks(range(1, len(data) + 1))
    ax.set_xticklabels([t[1] for t in data], rotation=90)
    ax.set_ylabel("Ungapped sequence length (nt)")
    ax.set_title("Sequence length by alignment, sorted by median", loc="left")
    ax.set_ylim(bottom=0)
    ax.grid(axis="y", color="#e1e0d9", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(muted)
    ax.tick_params(axis="x", length=0)
    fig.tight_layout()
    fig.savefig(OUTPUT, dpi=200)


if __name__ == "__main__":
    main()
