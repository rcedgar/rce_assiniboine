#!/usr/bin/env python3
"""Draw a multiple alignment with GFF annotations, one pixel per letter.

The MSA is drawn one pixel per letter, in the order of the file, with a title
above, and a legend and conservation graphs below. Letters are light gray and gaps
are white. Letters covered by an annotation have the color of its type, and gaps
inside an annotation stay white. Where annotations overlap, the type with the
shorter median length is drawn on top, so e.g. region does not hide CDS or
ribozyme.

By default the MSA is projected onto one reference sequence, so that one pixel is
one of its nucleotides and the x axis, drawn above and below the MSA, is position
in it. Only the columns where the reference has a letter are drawn, so insertions
relative to it are not shown; the title says how many letters that hides. The
reference is chosen automatically as the sequence with fewest gaps in the columns
where most sequences have a letter, then fewest hidden letters. See --reference,
and --reference none to go back to drawing alignment columns.

Sequences are matched by accession (label up to the first white space). GFF
coordinates refer to the original sequences, so if circular sequences were
rotated or reverse-complemented before they were aligned, give --rotate.

Conservation is the mean over a sliding window of the frequency of the most
common letter in each column:
  Nucleotide  window of 8 columns. Gaps count as differences.
  CDS         amino acids, by translating the CDS annotations with the standard
              code. Each column has the amino acid of the codon it is in, and the
              window is 24 columns = 8 codons. Only sequences with a CDS at the
              column count, and gaps inside a CDS count as differences. Not shown
              where less than 10% of sequences have a CDS. The arrowhead on the
              x axis is the strand of most of the CDSs relative to the MSA, right
              for + and left for -.
With --orf-consensus-pct, the CDS features are grouped into ORFs, for a GFF of
predicted ORFs such as one from reorf_faa_to_gff.py. Grouping is by strand, by 3'
end, since an ORF is defined by where it stops, and by reading frame. The frame of
an ORF is the position of each of its columns within its codon, so two ORFs are in
the same frame if they agree at --orf-frame-pct of the columns they share (the default,
70, allows for indels near the ends), which
needs at least 30 shared columns. Only ORFs in the same frame are homologous.
  1. CDSs on the same strand whose 3' ends are within --orf-end-tolerance columns
     are one ORF, and are then split by frame. CDSs that stop at the same place in
     different frames are not homologous and become different ORFs.
  2. ORFs that overlap, on the same strand and in the same frame, are the same ORF
     with a stop gained or lost in some of the sequences, and are merged. The name
     then says how many 3' ends it has. Only ORFs found in a fifth of
     --orf-consensus-pct of the sequences are considered, which bounds the work.
  3. An ORF found in at least --orf-consensus-pct of the sequences, after merging,
     is a consensus ORF, and the rest are drawn in medium gray.
Each consensus ORF gets its own color and conservation graph, drawn in that color.
Consensus ORFs can overlap, including on opposite strands; the one later along the
MSA is drawn on top.

An ORF that covers more than --max-orf-circle-pct of its sequence has no stop
codon anywhere in its frame, so the circle reads open all the way round. That is a
property of the sequence composition, not evidence of a gene, and both strands
usually show it at once, so such ORFs are dropped before grouping and appear in
neither the figure nor the ORF TSV.

With --orf-tsv, one line per consensus ORF with de novo diagnostics, for telling a
gene from noise or from the shadow of a gene on the other strand (see
doc/resolving_reorf_ORFs_using_nt_MSA.md):
  start, end    median 5' and 3' columns as shown (positions in the reference)
  codons        median length of the members
  intact_pct    percentage of sequences that have the ORF
  n_ends        number of distinct 3' columns (stop drift)
  p_stop        probability of a stop codon in a random codon, from the base
                composition of the sequences, complemented for a - ORF
  null_pct      100 * (1 - p_stop)^codons, chance of a random frame that long
  enrichment    intact_pct / null_pct
  opp_overlap   the consensus ORF on the other strand that overlaps this one most,
                opp_overlap_pct is the overlap as a percentage of this ORF's span
  shadow        yes if opp_overlap_pct >= 50 and the other ORF has higher
                intact_pct, or the same and fewer ends
  paired_pct    percentage of the ORF's columns in paired blocks (with --rnafold)
  candidate     yes if intact_pct > 90, n_ends <= 3, enrichment >= 100 and not
                a shadow

Windows are over the columns shown, i.e. after gappy columns are left out.

With --rnafold, a bar above the MSA shows consensus pairing. The state of a letter
is its partner column, or unpaired, and the consensus of a column is the most
common state, as a percentage of all sequences (so gaps count against it).
  1. Columns with consensus below --pairing-consensus-column-pct are ignored.
  2. A window of 8 is moved along the remaining columns. It is paired if more than
     --pairing-consensus-pair-pct of its columns have their consensus partners in
     one other window of 8.
  3. Consecutive paired windows are joined into a series. A series and its partner
     series are a block, and are drawn in the same color from their first to last
     paired column, including any unpaired or ignored columns between. Colors are a
     rainbow in order of the 5' side. Columns outside blocks are light gray.
     Lines above the bar join the centers of paired blocks.
With lower thresholds, blocks continue across larger bulges and internal loops, so
there are fewer and longer blocks.

Types in --draw-on-top are drawn again after the consensus ORFs, so that evidence
such as a ribozyme CM hit is not hidden by an ORF prediction drawn over it.

Colors are names or #rrggbb, or none to not draw the type. Types without a color in --colors get distinct
colors automatically. The color of each type is reported on stdout.

    python visualize_msa_and_gff.py --msa MSA.afa --gff ANNOTS.gff \\
        --colors ribozyme=magenta,CDS=cyan,region=none --output OUT.png
"""

import argparse
import colorsys
import csv
import os
import statistics
import sys
from collections import defaultdict

import numpy as np
from PIL import Image, ImageColor, ImageDraw, ImageFont

from msa_pairing import (WINDOW, choose_reference, get_block_arms,
                         get_consensus_partners, get_paired_series, read_msa,
                         read_rnafold)

LETTER_COLOR = (211, 211, 211)
GAP_COLOR = (255, 255, 255)
TEXT_COLOR = (0, 0, 0)
GRAPH_COLOR = (64, 64, 64)
OTHER_ORF_COLOR = (160, 160, 160)
MIN_SHARED_COLUMNS = 30     # fewest shared columns for a frame comparison
GRID_COLOR = (225, 225, 225)
AXIS_COLOR = (0, 0, 0)
BORDER = 30         # white space around the MSA, title and legend
FONT_SIZE = 20
SWATCH = 16         # size of the color squares in the legend
GRAPH_HEIGHT = 100
ARROW_LENGTH = 12   # arrowhead for strand
SCALE_TICK = 5      # length of a tick on the x axis, half that for a minor tick
TICK_STEPS = [10, 20, 25, 50, 100, 200, 250, 500, 1000, 2000, 2500, 5000, 10000]
MIN_TICK_GAP = 70   # fewest pixels between labelled ticks
TICK_FONT_SIZE = 14
PAIRING_HEIGHT = 30
PAIRING_TITLE = "Consensus pairing, paired blocks have the same color"
MIN_CDS_FRACTION = 0.1

CODON_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: CODON_AAS[16 * i + 4 * j + k]
               for i, a in enumerate("TCAG") for j, b in enumerate("TCAG")
               for k, c in enumerate("TCAG")}
COMPLEMENT = str.maketrans("ACGTRYKMBDHV", "TGCAYRMKVHDB")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--msa", required=True, help="aligned FASTA")
    p.add_argument("--gff", required=True)
    p.add_argument("--output", required=True, help="PNG file")
    p.add_argument("--colors", default="", help="type=color,type=color..., none to not draw a type")
    p.add_argument("--draw-on-top", default="", metavar="TYPES",
                   help="comma separated GFF types to draw after the consensus "
                        "ORFs, so that the ORFs do not hide them")
    p.add_argument("--reference", default="auto", metavar="ACC",
                   help="project the MSA onto this sequence, so that one pixel is one "
                        "of its nucleotides and the x axis is position in it: an "
                        "accession, auto (default) to pick the sequence with fewest "
                        "gaps where most sequences have a letter, or none to draw "
                        "alignment columns and use --strip-gappy-columns-pct")
    p.add_argument("--strip-gappy-columns-pct", type=float, default=75, metavar="PCT",
                   help="don't show columns with more than this percentage of "
                        "gaps (default 75, use 100 to show all)")
    p.add_argument("--title", help="title, shown above the line with MSA file name and size")
    p.add_argument("--rotate",
                   help="rotate.tsv from msa_rotate_clusters.py (fields acc, "
                        "start, strand), default is sequences are not rotated")
    p.add_argument("--orf-consensus-pct", type=float, default=0, metavar="PCT",
                   help="group the CDS features into ORFs, and treat an ORF found in "
                        "at least this percentage of sequences as a consensus ORF "
                        "(default 0, no grouping)")
    p.add_argument("--orf-frame-pct", type=float, default=70, metavar="PCT",
                   help="two ORFs are in the same frame if their codon positions "
                        "agree at this percentage of the columns they share "
                        "(default 70)")
    p.add_argument("--orf-end-tolerance", type=int, default=2, metavar="COLUMNS",
                   help="CDSs whose 3' ends are this many columns apart are still the "
                        "same ORF (default 2)")
    p.add_argument("--max-orf-circle-pct", type=float, default=95, metavar="PCT",
                   help="drop ORFs covering more than this percentage of their "
                        "sequence: they wrap the circle with no stop in frame "
                        "(default 95, use 100 to keep them)")
    p.add_argument("--orf-tsv", metavar="TSVFILE",
                   help="write de novo diagnostics of the consensus ORFs, needs "
                        "--orf-consensus-pct")
    p.add_argument("--rnafold", metavar="TXTFILE",
                   help="RNAfold output for the sequences in the MSA, with the same "
                        "rotation and strand, to show consensus pairing")
    p.add_argument("--pairing-consensus-column-pct", type=float, default=75, metavar="PCT",
                   help="ignore columns with lower consensus pairing (default 75)")
    p.add_argument("--pairing-consensus-pair-pct", type=float, default=50, metavar="PCT",
                   help="a window is paired if more than this percentage of its "
                        "columns pair with one other window (default 50)")
    p.add_argument("--pairing-gap", type=int, default=3, metavar="PIXELS",
                   help="white space between the horizontal lines joining paired "
                        "blocks (default 3)")
    args = p.parse_args()
    if args.pairing_gap < 0:
        p.error("--pairing-gap must be >= 0")
    if args.orf_tsv and args.orf_consensus_pct <= 0:
        p.error("--orf-tsv needs --orf-consensus-pct")
    return args


def parse_colors(s):
    """type -> (r, g, b), or None if the type is not to be drawn"""
    colors = {}
    for item in filter(None, s.split(",")):
        gff_type, eq, color = item.partition("=")
        if not eq:
            sys.exit(f"--colors: expected type=color, got '{item}'")
        if color == "none":
            colors[gff_type] = None
            continue
        try:
            colors[gff_type] = ImageColor.getrgb(color)[:3]
        except ValueError:
            sys.exit(f"--colors: unknown color '{color}'")
    return colors


def add_default_colors(colors, types):
    """Give each type without a color the candidate most unlike those in use."""
    candidates = [
        tuple(round(255 * x) for x in colorsys.hsv_to_rgb(h / 36, s, v))
        for s, v in ((1, 1), (1, 0.6), (0.5, 0.9)) for h in range(36)]
    used = [LETTER_COLOR, GAP_COLOR] + [c for c in colors.values() if c]
    for t in types:
        if t not in colors:
            colors[t] = max(candidates, key=lambda c: min(
                sum((a - b)**2 for a, b in zip(c, u)) for u in used))
            used.append(colors[t])


def get_scale(n_cols):
    """[(x, label or None)] for the x axis, labelled every TICK_STEPS[i] positions"""
    step = next((x for x in TICK_STEPS if x >= MIN_TICK_GAP), TICK_STEPS[-1])
    while n_cols / step > 40:            # keep the labels readable on a wide figure
        step = next((x for x in TICK_STEPS if x > step), step * 2)
    minor = step // 5
    ticks = []
    for pos in range(minor, n_cols + 1, minor):
        if pos % step == 0:
            ticks.append((pos - 1, str(pos)))
        elif minor >= 15:
            ticks.append((pos - 1, None))
    return ticks


def read_gff(path, accs):
    """Features of accs: acc -> [(type, start, end, strand, id)] 1-based, and
    acc -> length. Segments of one feature have the same id."""
    feats = {}
    lengths = {}
    with open(path) as f:
        for line_nr, line in enumerate(f):
            if line.startswith(("##FASTA", ">")):
                break
            if line.startswith("##sequence-region"):
                _, acc, _, end = line.split()
                lengths[acc] = int(end)
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] in accs:
                feat_id = next((x for x in fields[8].split(";") if x.startswith("ID=")),
                               line_nr)
                feats.setdefault(fields[0], []).append(
                    (fields[2], int(fields[3]), int(fields[4]), fields[6], feat_id))
    return feats, lengths


def read_rotate(path):
    """acc -> (start, strand)"""
    with open(path) as f:
        return {row["acc"]: (int(row["start"]), row["strand"])
                for row in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)}


def get_pairing_lines(arms):
    """[(column, column, level)] to join the centers of the two sides of each block.
    The closest pair is first, at level 1 next to the bar. Each line is one level
    above the lines it overlaps, so nested lines do not cross."""
    centers = sorted((((a + b) // 2, (c + d) // 2) for (a, b), (c, d) in arms),
                     key=lambda x: x[1] - x[0])
    lines = []
    for left, right in centers:
        below = [level for x1, x2, level in lines if x1 <= right and left <= x2]
        lines.append((left, right, 1 + max(below, default=0)))
    return lines


def make_pairing_bar(arms, n_cols):
    """RGB color of each column"""
    bar = np.full((n_cols, 3), LETTER_COLOR, dtype=np.uint8)
    # Outer blocks first, so that a block inside an arm of another is on top
    for i in sorted(range(len(arms)), key=lambda i: arms[i][0][0] - arms[i][1][1]):
        hue = 0.8 * i / max(1, len(arms) - 1)     # red to violet
        color = [round(255 * x) for x in colorsys.hsv_to_rgb(hue, 1, 0.95)]
        for first, last in arms[i]:
            bar[first:last + 1] = color
    return bar


def get_cds_positions(segments, strand):
    """0-based positions of a CDS in coding order, from its (start, end) segments."""
    segments = sorted(segments)
    if len(segments) > 1:
        # A CDS crossing the origin of a circle has segments at both ends of the
        # sequence, so the largest gap is outside the CDS, not an intron
        gaps = [segments[i + 1][0] - segments[i][1] for i in range(len(segments) - 1)]
        i = gaps.index(max(gaps)) + 1
        if segments[0][0] == 1:
            segments = segments[i:] + segments[:i]
    pos = np.concatenate([np.arange(start - 1, end) for start, end in segments])
    return pos[::-1] if strand == "-" else pos


def get_cds_features(acc_feats):
    """{(feature id, strand): [(start, end)]} of the CDS features of one sequence"""
    segments = {}
    for t, start, end, strand, feat_id in acc_feats:
        if t == "CDS":
            segments.setdefault((feat_id, strand), []).append((start, end))
    return segments


def translate_cds(acc_feats, seq, pos_to_col, is_rc):
    """Amino acid of each column of an MSA row as ASCII, "-" for gaps inside a CDS
    and 0 outside, and strand of each column relative to the row as 1, -1 or 0 for no
    CDS. is_rc is true if the row is the reverse complement of the GFF."""
    cds_segments = get_cds_features(acc_feats)
    aas = np.zeros(len(seq), dtype=np.uint8)
    strands = np.zeros(len(seq), dtype=np.int8)
    for (_, strand), segments in cds_segments.items():
        cols = pos_to_col[get_cds_positions(segments, strand)]
        nts = "".join(seq[c] for c in cols).upper().replace("U", "T")
        is_minus = (strand == "-") != is_rc
        strands[cols[:len(cols) // 3 * 3]] = -1 if is_minus else 1
        if is_minus:
            nts = nts.translate(COMPLEMENT)
        for i in range(0, len(nts) - 2, 3):
            aas[cols[i:i + 3]] = ord(CODON_TABLE.get(nts[i:i + 3], "X"))

    # A gap is inside a CDS if the letters on both sides are, in the circle
    cols = np.sort(pos_to_col)
    in_cds = aas[cols] != 0
    prev = np.searchsorted(cols, np.arange(len(seq)), side="right") - 1
    is_gap = np.ones(len(seq), dtype=bool)
    is_gap[cols] = False
    gaps_in_cds = is_gap & in_cds[prev] & in_cds[(prev + 1) % len(cols)]
    aas[gaps_in_cds] = ord("-")
    strands[gaps_in_cds] = strands[cols[prev[gaps_in_cds]]]
    return aas, strands


def get_orfs(msa, feats, mappings, shown, n_cols, max_circle_pct=100):
    """Every CDS feature as (row, feature id, strand relative to the MSA, 5' column,
    3' column, codons, frame), where frame is the position of each column within its
    codon, or -1 for the columns the ORF does not cover. ORFs covering more than
    max_circle_pct of their sequence are left out, see --max-orf-circle-pct.
    Returns the ORFs and the number dropped."""
    orfs = []
    n_whole = 0
    for row, (acc, seq) in enumerate(msa):
        pos_to_col, is_rc = mappings[row]
        for (feat_id, strand), segments in get_cds_features(feats.get(acc, [])).items():
            positions = get_cds_positions(segments, strand)
            if 100 * len(positions) > max_circle_pct * len(pos_to_col):
                n_whole += 1        # wraps the circle, no stop in frame
                continue
            cols = shown[pos_to_col[positions]]
            inside = cols >= 0      # an ORF can reach into columns not shown
            if not inside.any():
                continue
            frame = np.full(n_cols, -1, dtype=np.int8)
            frame[cols[inside]] = np.arange(len(cols))[inside] % 3
            rel = "-" if (strand == "-") != is_rc else "+"
            orfs.append((row, feat_id, rel, int(cols[inside][0]), int(cols[inside][-1]),
                         len(cols) // 3, frame))
    return orfs, n_whole


def same_frame(frame1, frame2, min_pct):
    """Whether two frames agree at min_pct of the columns they both cover. None if
    they share too few columns to tell."""
    shared = (frame1 >= 0) & (frame2 >= 0)
    if int(shared.sum()) < MIN_SHARED_COLUMNS:
        return None
    return 100 * float((frame1[shared] == frame2[shared]).mean()) >= min_pct


def get_group_frame(group):
    """The commonest frame of a group of ORFs, over the columns that most of its
    members cover, and -1 elsewhere."""
    n_cols = len(group[0][6])
    counts = np.zeros((3, n_cols), dtype=int)
    for orf in group:
        covered = orf[6] >= 0
        counts[orf[6][covered], np.flatnonzero(covered)] += 1
    total = counts.sum(axis=0)
    return np.where(total >= 0.5 * total.max(), counts.argmax(axis=0), -1).astype(np.int8)


def split_by_frame(members, min_pct):
    """Split ORFs that stop at the same place into groups of one frame, the
    commonest frame first"""
    groups = []
    rest = sorted(members, key=lambda orf: -orf[5])
    while rest:
        seed, rest = rest[0], rest[1:]
        group, left = [seed], []
        for orf in rest:
            (group if same_frame(seed[6], orf[6], min_pct) else left).append(orf)
        groups.append(group)
        rest = left
    return sorted(groups, key=lambda g: -len(g))


def merge_same_frame(groups, min_pct):
    """Merge groups on the same strand that overlap and are in the same frame: one
    ORF with a stop gained or lost in some of the sequences"""
    frames = [get_group_frame(g) for g in groups]
    parent = list(range(len(groups)))

    def find(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for i in range(len(groups)):
        for j in range(i + 1, len(groups)):
            if groups[i][0][2] == groups[j][0][2] and same_frame(frames[i], frames[j],
                                                                 min_pct):
                parent[find(i)] = find(j)
    merged = defaultdict(list)
    for i, group in enumerate(groups):
        merged[find(i)] += group
    return list(merged.values())


def group_orfs(msa, feats, mappings, shown, n_cols, tolerance, min_pct, frame_pct,
               max_circle_pct=100):
    """Group the CDS features into ORFs by strand, 3' end and frame. Returns the
    consensus ORFs in order along the MSA, each as (name, strand, {row: {feature
    ids}}), the (row, feature id) pairs of all the other CDSs, and for each
    consensus ORF a dict of start and end (median 5' and 3' columns, as shown),
    codons (median) and n_ends (distinct 3' columns), and the number of
    whole-circle ORFs dropped."""
    buckets = defaultdict(list)
    all_orfs, n_whole = get_orfs(msa, feats, mappings, shown, n_cols, max_circle_pct)
    for orf in all_orfs:
        buckets[orf[2], orf[4]].append(orf)

    # Merge 3' ends within tolerance into the end of the commonest ORF nearby
    centers = defaultdict(list)
    by_end = defaultdict(list)
    for strand, end in sorted(buckets, key=lambda k: (-len(buckets[k]), k)):
        near = [c for c in centers[strand] if abs(c - end) <= tolerance]
        if near:
            center = min(near, key=lambda c: abs(c - end))
        else:
            center = end
            centers[strand].append(end)
        by_end[strand, center] += buckets[strand, end]

    groups = []
    for members in by_end.values():
        groups += split_by_frame(members, frame_pct)

    n_seqs = lambda group: 100 * len({orf[0] for orf in group}) / len(msa)
    big = [g for g in groups if n_seqs(g) >= min_pct / 5]
    merged = merge_same_frame(big, frame_pct)
    consensus = [g for g in merged if n_seqs(g) >= min_pct]
    others = [(orf[0], orf[1]) for g in groups + merged
              if g not in big and g not in consensus for orf in g]

    named = []
    for group in consensus:
        rows = defaultdict(set)
        for orf in group:
            rows[orf[0]].add(orf[1])
        strand = group[0][2]
        start = int(statistics.median(orf[3] for orf in group))
        end = int(statistics.median(orf[4] for orf in group))
        codons = int(statistics.median(orf[5] for orf in group))
        n_ends = len({orf[4] for orf in group})
        name = (f"ORF {strand} {start + 1}-{end + 1}, {codons} codons, "
                f"{100 * len(rows) / len(msa):.0f}%")
        if n_ends > 1:
            name += f", {n_ends} stops"
        stats = {"start": start, "end": end, "codons": codons, "n_ends": n_ends}
        named.append((start, name, strand, dict(rows), stats))
    named.sort(key=lambda x: x[:2])
    return [x[1:4] for x in named], others, [x[4] for x in named], n_whole


def get_p_stop(nts, strand):
    """P(stop codon) for a random codon from the base composition of nts (rows x
    columns of ASCII), on the reverse complement if strand is -"""
    counts = {c: int((nts == ord(c)).sum()) for c in "ACGT"}
    total = sum(counts.values())
    f = {c: counts[c] / total for c in "ACGT"}
    if strand == "-":
        f = {c: f[c.translate(COMPLEMENT)] for c in "ACGT"}
    return sum(f[a] * f[b] * f[c] for a, b, c in ("TAA", "TAG", "TGA"))


def get_orf_columns(start, end, strand, n_cols):
    """Columns shown covered by an ORF from its 5' to its 3' column. The sequences
    are circular, so an ORF can cross the origin: a + ORF with end < start, or a
    - ORF with end > start."""
    first, last = (start, end) if strand == "+" else (end, start)
    if first <= last:
        return set(range(first, last + 1))
    return set(range(first, n_cols)) | set(range(0, last + 1))


def write_orf_tsv(path, msa_name, n_seqs, reference, orfs, orf_stats, nts, arms,
                  n_cols):
    """De novo diagnostics of the consensus ORFs, see --orf-tsv. arms are the
    paired blocks from get_block_arms(), or None without --rnafold. n_cols is the
    number of columns shown."""
    paired = None
    if arms is not None:
        paired = set()
        for arm_pair in arms:
            for first, last in arm_pair:
                paired.update(range(first, last + 1))
    p_stop = {s: get_p_stop(nts, s) for s in "+-"}
    rows = []
    for (name, strand, members), st in zip(orfs, orf_stats):
        cols = get_orf_columns(st["start"], st["end"], strand, n_cols)
        intact = 100 * len(members) / n_seqs
        null = 100 * (1 - p_stop[strand]) ** st["codons"]
        rows.append(dict(name=name, strand=strand, cols=cols, intact=intact,
                         null=null, p_stop=p_stop[strand], **st))
    with open(path, "w") as f:
        print("msa", "seqs", "reference", "name", "strand", "start", "end", "codons",
              "intact_pct", "n_ends", "p_stop", "null_pct", "enrichment",
              "opp_overlap", "opp_overlap_pct", "shadow", "paired_pct", "candidate",
              sep="\t", file=f)
        for r in rows:
            span = len(r["cols"])
            opp, opp_pct = None, 0.0
            for o in rows:
                if o["strand"] != r["strand"]:
                    overlap = len(r["cols"] & o["cols"])
                    if overlap > 0 and 100 * overlap / span > opp_pct:
                        opp, opp_pct = o, 100 * overlap / span
            shadow = (opp is not None and opp_pct >= 50
                      and (opp["intact"], -opp["n_ends"]) > (r["intact"], -r["n_ends"]))
            enrichment = r["intact"] / r["null"] if r["null"] > 0 else float("inf")
            paired_pct = ("" if paired is None else
                          f"{100 * len(r['cols'] & paired) / span:.0f}")
            candidate = (r["intact"] > 90 and r["n_ends"] <= 3 and enrichment >= 100
                         and not shadow)
            print(msa_name, n_seqs, reference, r["name"], r["strand"], r["start"] + 1,
                  r["end"] + 1, r["codons"], f"{r['intact']:.1f}", r["n_ends"],
                  f"{r['p_stop']:.4f}", f"{r['null']:.3g}", f"{enrichment:.3g}",
                  opp["name"] if opp else "", f"{opp_pct:.0f}",
                  "yes" if shadow else "no", paired_pct,
                  "yes" if candidate else "no", sep="\t", file=f)


def get_cds_segments(strands):
    """[(first, last, strand)] for each run of columns where enough sequences have a
    CDS, split where the strand of most of them changes. strands is rows x columns."""
    has_cds = (strands != 0).sum(axis=0) >= max(1, MIN_CDS_FRACTION * len(strands))
    majority = np.where(strands.sum(axis=0, dtype=int) >= 0, 1, -1) * has_cds
    segments = []
    for col, strand in enumerate(majority.tolist()):
        if strand == 0:
            continue
        if segments and segments[-1][1:] == (col - 1, strand):
            segments[-1] = (segments[-1][0], col, strand)
        else:
            segments.append((col, col, strand))
    return segments


def get_conservation(letters, alphabet, window, min_fraction):
    """Windowed frequency of the most common letter. letters is rows x columns of
    ASCII, with 0 for rows to leave out of a column. NaN where not defined."""
    n = (letters != 0).sum(axis=0)
    top = np.max([(letters == ord(c)).sum(axis=0) for c in alphabet], axis=0)
    freqs = np.where(n >= max(1, min_fraction * len(letters)), top / np.maximum(n, 1), np.nan)
    result = np.full(len(freqs), np.nan)
    if len(freqs) >= window:
        means = np.lib.stride_tricks.sliding_window_view(freqs, window).mean(axis=1)
        result[window // 2:window // 2 + len(means)] = means
    return result


def draw_figure(msa_image, titles, legend, pairing_bar, pairing_lines,
                pairing_gap, scale, graphs):
    """Draw the figure, from top to bottom: titles; the pairing lines and bar
    (pairing_bar is the color of each column, or None for no bar); the x axis scale,
    which is [(x, label or None)]; the MSA; the scale again; legend [(type, color)];
    and graphs [(title, lines, axis segments)]. Lines are [(value for each column,
    color)] and axis segments are (first column, last column, strand), where strand
    is 1 or -1 for an arrowhead to the right or left and 0 for none. pairing_lines
    are from get_pairing_lines(), drawn pairing_gap pixels apart."""
    font = ImageFont.load_default(size=FONT_SIZE)
    tick_font = ImageFont.load_default(size=TICK_FONT_SIZE)
    line_height = sum(font.getmetrics())
    left = BORDER + round(tick_font.getlength("0.0")) + 8     # room for y axis labels
    item_widths = [SWATCH + 8 + round(font.getlength(t)) for t, _ in legend]
    inner_width = max([msa_image.width] + item_widths
                      + [round(font.getlength(t)) for t in titles + [g[0] for g in graphs]]
                      + [round(font.getlength(PAIRING_TITLE)) if pairing_bar is not None else 0])

    # Legend items from left to right, in as many lines as needed
    positions = []
    x = line = 0
    for w in item_widths:
        if x > 0 and x + w > inner_width:
            x = 0
            line += 1
        positions.append((x, line))
        x += w + 30
    n_lines = line + 1 if legend else 0

    # From top to bottom: titles, pairing, MSA, legend, graphs
    pairing_top = BORDER + len(titles) * line_height + 6
    level_height = 1 + pairing_gap      # lines are 1 pixel wide
    bar_top = (pairing_top + line_height + 6
               + level_height * max((level for _, _, level in pairing_lines), default=0))
    scale_height = sum(tick_font.getmetrics()) + SCALE_TICK + 4 if scale else 0
    msa_top = (pairing_top + 4 if pairing_bar is None
               else bar_top + PAIRING_HEIGHT + 10) + scale_height
    msa_bottom = msa_top + msa_image.height
    legend_top = msa_bottom + scale_height + 10
    graphs_top = legend_top + n_lines * line_height + 15
    graph_step = line_height + 6 + GRAPH_HEIGHT + 15
    canvas = Image.new("RGB", (left + inner_width + BORDER,
                               graphs_top + len(graphs) * graph_step + BORDER), GAP_COLOR)
    draw = ImageDraw.Draw(canvas)
    for i, title in enumerate(titles):
        draw.text((left, BORDER + i * line_height), title, font=font, fill=TEXT_COLOR)
    for (t, color), (x, line) in zip(legend, positions):
        x += left
        y = legend_top + line * line_height
        mid = y + line_height // 2
        draw.rectangle((x, mid - SWATCH // 2, x + SWATCH - 1, mid + SWATCH // 2 - 1),
                       fill=color)
        draw.text((x + SWATCH + 8, y), t, font=font, fill=TEXT_COLOR)
    canvas.paste(msa_image, (left, msa_top))
    for x, label in scale:
        length = SCALE_TICK if label else SCALE_TICK // 2
        for y, sign in ((msa_top - 1, -1), (msa_bottom, 1)):
            draw.line((left + x, y, left + x, y + sign * length), fill=AXIS_COLOR)
        if label:
            draw.text((left + x, msa_top - SCALE_TICK - 2), label, font=tick_font,
                      fill=TEXT_COLOR, anchor="mb")
            draw.text((left + x, msa_bottom + SCALE_TICK + 2), label, font=tick_font,
                      fill=TEXT_COLOR, anchor="mt")
    if pairing_bar is not None:
        draw.text((left, pairing_top), PAIRING_TITLE, font=font, fill=TEXT_COLOR)
        canvas.paste(Image.fromarray(np.tile(pairing_bar, (PAIRING_HEIGHT, 1, 1))),
                     (left, bar_top))
        for x1, x2, level in pairing_lines:
            y = bar_top - level_height * level
            draw.line([(left + x1, bar_top - 1), (left + x1, y),
                       (left + x2, y), (left + x2, bar_top - 1)], fill=GRAPH_COLOR)

    for i, (title, lines, segments) in enumerate(graphs):
        top = graphs_top + i * graph_step
        draw.text((left, top), title, font=font, fill=TEXT_COLOR)
        bottom = top + line_height + 6 + GRAPH_HEIGHT
        for tick in (0, 0.5, 1):
            y = bottom - round(tick * GRAPH_HEIGHT)
            for first, last, _ in segments:
                draw.line((left + first, y, left + last, y),
                          fill=GRID_COLOR if tick > 0 else AXIS_COLOR)
            draw.text((left - 8, y), f"{tick:.1f}", font=tick_font, fill=TEXT_COLOR,
                      anchor="rm")
        for values, color in lines:
            ys = bottom - values * GRAPH_HEIGHT
            for col in range(len(values) - 1):
                if not np.isnan(ys[col:col + 2]).any():
                    draw.line((left + col, round(ys[col]), left + col + 1, round(ys[col + 1])),
                              fill=color, width=2)
        for first, last, strand in segments:
            if strand != 0:
                tip = left + (last if strand > 0 else first)
                base = tip - strand * ARROW_LENGTH
                half = ARROW_LENGTH // 2
                draw.polygon([(tip, bottom), (base, bottom - half), (base, bottom + half)],
                             fill=AXIS_COLOR)
    return canvas


def main():
    args = parse_args()
    colors = parse_colors(args.colors)
    msa = read_msa(args.msa)
    accs = {acc for acc, _ in msa}
    feats, gff_lengths = read_gff(args.gff, accs)
    rotations = read_rotate(args.rotate) if args.rotate else None

    type_lengths = {}
    for acc_feats in feats.values():
        for t, start, end, _, _ in acc_feats:
            type_lengths.setdefault(t, []).append(end - start + 1)
    # Longest first, so that shorter types are drawn on top
    types = sorted(type_lengths, key=lambda t: (-statistics.median(type_lengths[t]), t))

    # Column of each position of each sequence, and whether it is reverse complemented
    is_gap = np.empty((len(msa), len(msa[0][1])), dtype=bool)
    nts = np.empty(is_gap.shape, dtype=np.uint8)
    mappings = []
    for row, (acc, seq) in enumerate(msa):
        letters = np.frombuffer(seq.upper().replace("U", "T").encode("ascii"), dtype=np.uint8)
        nts[row] = letters
        is_gap[row] = (letters == ord("-")) | (letters == ord("."))
        cols = np.flatnonzero(~is_gap[row])
        length = len(cols)
        if gff_lengths.get(acc, length) != length:
            sys.exit(f"{acc}: length is {length} in MSA, {gff_lengths[acc]} in GFF")
        pos_to_col, strand = cols, "+"
        if rotations is not None:
            if acc not in rotations:
                sys.exit(f"{args.rotate}: {acc} not found")
            start, strand = rotations[acc]
            pos = np.arange(length)
            if strand == "-":
                pos = length - 1 - pos
            pos_to_col = cols[(pos - start) % length]
        mappings.append((pos_to_col, strand == "-"))
        for t, start, end, _, _ in feats.get(acc, []):
            if not 1 <= start <= end <= length:
                sys.exit(f"{acc}: {t} {start}-{end} is outside sequence of length {length}")

    if args.reference == "none":
        reference = None
        keep = 100 * is_gap.mean(axis=0) <= args.strip_gappy_columns_pct
        if not keep.any():
            sys.exit(f"all columns have > {args.strip_gappy_columns_pct:g}% gaps")
    else:
        if args.reference == "auto":
            reference = choose_reference(is_gap)
        else:
            rows = [row for row, (acc, _) in enumerate(msa) if acc == args.reference]
            if not rows:
                sys.exit(f"--reference: {args.reference} is not in the MSA")
            reference = rows[0]
        keep = ~is_gap[reference]
    shown = np.where(keep, np.cumsum(keep) - 1, -1)

    orfs, other_orfs, orf_stats, n_whole = [], [], [], 0
    if args.orf_consensus_pct > 0:
        orfs, other_orfs, orf_stats, n_whole = group_orfs(
            msa, feats, mappings, shown, len(shown), args.orf_end_tolerance,
            args.orf_consensus_pct, args.orf_frame_pct, args.max_orf_circle_pct)
        types = [t for t in types if t != "CDS"]
    for t in colors:
        if t not in type_lengths and t not in [name for name, _, _ in orfs]:
            print(f"WARNING: no {t} annotations for this MSA", file=sys.stderr)
    add_default_colors(colors, types + [name for name, _, _ in orfs])

    # Draw the MSA: letters, then the annotations, then the consensus ORFs on top
    image = np.full((len(msa), len(msa[0][1]), 3), GAP_COLOR, dtype=np.uint8)
    for row, (acc, seq) in enumerate(msa):
        pos_to_col = mappings[row][0]
        image[row, pos_to_col] = LETTER_COLOR
        for t, start, end, _, _ in sorted(feats.get(acc, []),
                                          key=lambda x: types.index(x[0])
                                          if x[0] in types else -1):
            if t in types and colors[t] is not None:
                image[row, pos_to_col[start - 1:end]] = colors[t]

    def draw_orfs(items, color):
        """items are (row, feature id); color None means the color of the ORF"""
        for row, feat_id in items:
            acc, seq = msa[row]
            pos_to_col = mappings[row][0]
            for (fid, strand), segments in get_cds_features(feats[acc]).items():
                if fid == feat_id:
                    image[row, pos_to_col[get_cds_positions(segments, strand)]] = color

    draw_orfs(other_orfs, OTHER_ORF_COLOR)
    for name, _, rows in orfs:
        if colors[name] is not None:
            draw_orfs([(row, fid) for row, ids in rows.items() for fid in ids],
                      colors[name])

    # Drawn last, over the ORFs, so that a prediction cannot hide the evidence
    on_top = [t for t in args.draw_on_top.split(",") if t]
    for t in on_top:
        if t not in type_lengths:
            print(f"WARNING: --draw-on-top: no {t} annotations for this MSA",
                  file=sys.stderr)
    for row, (acc, seq) in enumerate(msa):
        pos_to_col = mappings[row][0]
        for t, start, end, _, _ in feats.get(acc, []):
            if t in on_top and colors.get(t) is not None:
                image[row, pos_to_col[start - 1:end]] = colors[t]

    image = image[:, keep]
    if reference is None:
        size = f"{image.shape[0]} sequences, {image.shape[1]} columns"
        n_stripped = int((~keep).sum())
        if n_stripped:
            size += (f" ({n_stripped} with > {args.strip_gappy_columns_pct:g}% gaps "
                     "not shown)")
    else:
        hidden = int((~is_gap[:, ~keep]).sum())
        size = (f"{image.shape[0]} sequences, x axis is {msa[reference][0]}, "
                f"{image.shape[1]} nt ({100 * hidden / int((~is_gap).sum()):.1f}% of the "
                "letters of the other sequences are in insertions, not shown)")

    def conservation_graph(title, which, color=GRAPH_COLOR):
        """which is {row: {feature ids}}, or None for every CDS"""
        aas = np.zeros(is_gap.shape, dtype=np.uint8)
        cds_strands = np.zeros(is_gap.shape, dtype=np.int8)
        for row, (acc, seq) in enumerate(msa):
            if which is not None and row not in which:
                continue
            acc_feats = [f for f in feats.get(acc, [])
                         if which is None or f[4] in which[row]]
            pos_to_col, is_rc = mappings[row]
            aas[row], cds_strands[row] = translate_cds(acc_feats, seq, pos_to_col, is_rc)
        aas = aas[:, keep]
        values = get_conservation(aas, sorted(set(CODON_AAS)), 3 * WINDOW,
                                  MIN_CDS_FRACTION)
        return (title, [(values, color)], get_cds_segments(cds_strands[:, keep]))

    graphs = [(f"Nucleotide conservation, window {WINDOW} nt",
               [(get_conservation(nts[:, keep], "ACGT", WINDOW, 0), GRAPH_COLOR)],
               [(0, image.shape[1] - 1, 0)])]
    suffix = f" amino acid conservation, window {WINDOW} codons"
    if orfs:
        graphs += [conservation_graph(name + suffix, rows, colors[name])
                   for name, _, rows in orfs]
    elif "CDS" in types:
        graphs.append(conservation_graph("CDS" + suffix, None))

    pairing_bar = None
    pairing_lines = []
    arms = None
    if args.rnafold:
        partners = get_consensus_partners(msa, read_rnafold(args.rnafold), keep,
                                          args.pairing_consensus_column_pct)
        series = get_paired_series(partners, args.pairing_consensus_pair_pct)
        arms = get_block_arms(series)
        pairing_bar = make_pairing_bar(arms, image.shape[1])
        pairing_lines = get_pairing_lines(arms)

    if args.orf_tsv:
        write_orf_tsv(args.orf_tsv, os.path.basename(args.msa), len(msa),
                      "" if reference is None else msa[reference][0], orfs, orf_stats,
                      nts, arms, int(keep.sum()))

    titles = [args.title] if args.title else []
    titles.append(f"{os.path.basename(args.msa)}: {size}")
    legend = [(t, colors[t]) for t in types if colors[t] is not None]
    legend += [(name, colors[name]) for name, _, _ in orfs if colors[name] is not None]
    if other_orfs:
        legend.append(("other ORF", OTHER_ORF_COLOR))
    draw_figure(Image.fromarray(image), titles, legend, pairing_bar, pairing_lines,
                args.pairing_gap, get_scale(image.shape[1]), graphs).save(args.output)

    print(f"{args.output}: {size}, "
          f"{len(accs - set(feats))} sequences without annotations")
    for t in types:
        color = "none" if colors[t] is None else "#%02x%02x%02x" % colors[t]
        print(f"{t}\t{color}\t{len(type_lengths[t])} annotations")
    for name, _, rows in orfs:
        n = sum(len(ids) for ids in rows.values())
        color = "#%02x%02x%02x" % colors[name]
        print(f"{name}\t{color}\t{n} ORFs in {len(rows)} sequences")
    if orfs:
        print(f"other ORF\t{'#%02x%02x%02x' % OTHER_ORF_COLOR}\t{len(other_orfs)} ORFs")
    if n_whole:
        print(f"whole-circle ORFs dropped\t.\t{n_whole} ORFs covering > "
              f"{args.max_orf_circle_pct:g}% of their sequence")
    if args.rnafold:
        n_paired = sum(p is not None for _, p in partners)
        print(f"pairing: {len(partners)} columns with consensus, {n_paired} paired, "
              f"{2 * sum(map(len, series))} in {len(series)} blocks")
        for ((a, b), (c, d)), pairs in zip(arms, series):
            print(f"block\t{a + 1}-{b + 1}\t{c + 1}-{d + 1}\t{len(pairs)} pairs")


if __name__ == "__main__":
    main()
