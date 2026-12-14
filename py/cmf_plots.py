#!/usr/bin/env python3
"""Stage 5 plots for claude_plans/cmfinder_denovo.md (Question 3).

Reads OUT_DIR/analysis/{motif_labels,tail_precision,recovery_by_family}.tsv
written by cmf_analysis.py. Static PNGs, 3 categorical hues at most
(reference palette slots 1-3), gray for references.
Usage: cmf_plots.py OUT_DIR
"""
import csv
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = sys.argv[1]
A = os.path.join(D, "analysis")
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({
	"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
	"xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
	"axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
	"grid.linewidth": 0.6, "axes.axisbelow": True, "figure.dpi": 150,
})


def rows(name):
	return list(csv.DictReader(open(os.path.join(A, name)), delimiter="\t"))

lab = rows("motif_labels.tsv")
for r in lab:
	for k in ("score", "score_ambi", "score_mirror", "span", "breadth"):
		r[k] = float(r[k])

# 1. score distributions by class, small multiples on one x axis
classes = [("known", "overlaps a known ribozyme (>= 90% of instances)"),
	("mixed", "mixed: some instances overlap a known ribozyme"),
	("antisense", "antisense: overlaps a known ribozyme, mostly on the other strand"),
	("novel", "novel: no instance overlaps a known ribozyme"),
	("shuffled", "shuffled-group null: CMfinder on shuffled members")]
for sc in ("score", "score_ambi", "score_mirror"):
	fig, axs = plt.subplots(len(classes), 1, figsize=(6, 8), sharex=True)
	bins = [i / 40 for i in range(41)]
	for ax, (c, desc) in zip(axs, classes):
		v = [r[sc] for r in lab if r["label"] == c]
		if v:
			ax.hist(v, bins=bins, color=BLUE, edgecolor="white", linewidth=0.8,
				weights=[1.0 / len(v)] * len(v))
			med = sorted(v)[len(v) // 2]
			ax.axvline(med, color=INK, linewidth=1, linestyle="--")
			ax.text(med, ax.get_ylim()[1] * 0.85, " median %.2f" % med,
				color=INK, fontsize=8)
		ax.set_title("%s (n=%d)" % (desc, len(v)), loc="left", fontsize=9,
			color=INK)
		ax.set_ylabel("fraction")
	axs[-1].set_xlabel("de novo motif %s (mean percentile rank of CM-free features)"
		% {"score": "score", "score_ambi": "score incl. both-strand fraction",
		"score_mirror": "score incl. rod-mirror fraction"}[sc])
	fig.suptitle("De novo score by motif class", x=0.01, ha="left",
		fontsize=11, color=INK)
	fig.tight_layout()
	fig.savefig(os.path.join(A, "fig1_score_by_class_%s.png" % sc))
	plt.close(fig)

# 2. tail precision vs N, log x, base rate line
tp = rows("tail_precision.tsv")
fig, ax = plt.subplots(figsize=(6, 4))
base = None
# solid / dashed / dotted so coinciding curves stay distinguishable
for sc, col, ls, name in (("score", BLUE, "-", "score (CM-free features)"),
		("score_ambi", ORANGE, "--", "score + both-strand fraction"),
		("score_mirror", AQUA, ":", "score + rod-mirror fraction")):
	t = [r for r in tp if r["score"] == sc]
	N = [int(r["N"]) for r in t]
	P = [100 * float(r["precision_known_or_mixed"]) for r in t]
	ax.plot(N, P, color=col, linewidth=2, linestyle=ls, label=name)
	base = 100 * float(t[0]["base_rate"])
ax.axhline(base, color=INK2, linewidth=1, linestyle="--")
ax.text(min(N), base + 1.5, "base rate %.1f%% (all %d real motifs)" % (base,
	max(N)), color=INK2, fontsize=8, ha="left", va="bottom")
ax.set_xscale("log")
ax.set_ylim(0, 100)
ax.set_xlabel("top N motifs by de novo score (log scale)")
ax.set_ylabel("% known or mixed (sense-strand overlap)")
ax.set_title("Tail precision vs base rate (real motifs; lift = precision / base)",
	loc="left", fontsize=10, color=INK)
ax.legend(frameon=False, loc="upper right")
fig.tight_layout()
fig.savefig(os.path.join(A, "fig2_tail_precision.png"))
plt.close(fig)

# 3. per-family recovery, all real motifs; discarded vs clustered, chance ticks
rec = [r for r in rows("recovery_by_family.tsv") if r["motif_set"] == "all"
	and int(r["loci"]) >= 10]
fams = []
for r in rec:
	if r["family"] not in fams:
		fams.append(r["family"])
fams.sort(key=lambda f: (f in ("hhr_all_270322", "newhhr2_b",
	"fusarihhr1_NCBI_2_10", "Hammerhead_II"), f))
fig, ax = plt.subplots(figsize=(6.5, 0.5 * len(fams) + 1.5))
h = 0.36
for i, fam in enumerate(fams):
	for j, (cls, col) in enumerate((("discarded", BLUE), ("clustered", AQUA))):
		r = [x for x in rec if x["family"] == fam and x["set"] == cls]
		if not r:
			continue
		r = r[0]
		y = i + (j - 0.5) * (h + 0.04)
		ax.barh(y, float(r["pct"]), height=h, color=col,
			label=cls + " by old pipeline" if i == 0 else None)
		ax.plot([float(r["chance_pct"])] * 2, [y - h / 2, y + h / 2], color=INK,
			linewidth=1.5)
		ax.text(float(r["pct"]) + 1, y, "%.0f%% of %s" % (float(r["pct"]),
			r["loci"]), va="center", fontsize=7, color=INK2)
ax.set_yticks(range(len(fams)))
ax.set_yticklabels([f + (" (hammerhead)" if f in ("hhr_all_270322", "newhhr2_b",
	"fusarihhr1_NCBI_2_10") else "") for f in fams])
ax.invert_yaxis()
ax.set_xlim(0, 125)
ax.set_xticks([0, 20, 40, 60, 80, 100])
ax.set_xlabel("% of CM loci >= 50% covered by a motif instance\n"
	"(black tick: same loci at random offsets)")
ax.set_title("Known-ribozyme recovery per family", loc="left", fontsize=10,
	color=INK)
ax.legend(frameon=False, loc="lower right", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(A, "fig3_recovery_by_family.png"))
plt.close(fig)

# 4. span and breadth, known vs novel, small multiples
fig, axs = plt.subplots(2, 2, figsize=(7, 4.5), sharex="col")
for i, c in enumerate(("known", "novel")):
	v = [r for r in lab if r["label"] == c]
	sp = [r["span"] for r in v]
	br = [math.log10(1 + r["breadth"]) for r in v]
	if v:
		axs[i][0].hist(sp, bins=30, color=BLUE, edgecolor="white", linewidth=0.8)
		axs[i][1].hist(br, bins=30, color=BLUE, edgecolor="white", linewidth=0.8)
	axs[i][0].set_title("%s (n=%d): span" % (c, len(v)), loc="left", fontsize=9)
	axs[i][1].set_title("%s: breadth" % c, loc="left", fontsize=9)
	axs[i][0].set_ylabel("motifs")
axs[1][0].set_xlabel("mean instance length, nt")
axs[1][1].set_xlabel("log10(1 + elements hit above null max)")
fig.suptitle("Motif span and breadth, known vs novel", x=0.01, ha="left",
	fontsize=11, color=INK)
fig.tight_layout()
fig.savefig(os.path.join(A, "fig4_span_breadth.png"))
plt.close(fig)
print("plots written to", A)
