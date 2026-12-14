#!/usr/bin/env python3
"""Plots and markdown tables for denovo_evaluation/ (from denovo_eval_loci.py).
Usage: denovo_eval_plots.py OUT_DIR
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = sys.argv[1]
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
GRAY, INK, INK2, GRID = "#a6a6a6", "#191919", "#666666", "#e6e6e6"
SEQ = ["#bcd7f5", "#7fb2ea", "#3d88dc", "#1a5aa6"]   # one hue, light -> dark
plt.rcParams.update({
	"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
	"xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
	"axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
	"grid.linewidth": 0.6, "axes.axisbelow": True, "figure.dpi": 150,
})


def rows(name):
	return list(csv.DictReader(open(os.path.join(D, name)), delimiter="\t"))

rec = rows("recall_by_family.tsv")
side = rows("denovo_loci_breakdown.tsv")
sc = rows("recall_by_cm_score.tsv")
ef = rows("denovo_loci_by_element_family.tsv")
Ns = sorted({int(r["N"]) for r in side})
cov = {int(r["N"]): float(r["coverage_pct"]) for r in side}
fams = []
for r in rec:
	if r["family"] not in fams:
		fams.append(r["family"])
HH = {"hhr_all_270322", "newhhr2_b", "fusarihhr1_NCBI_2_10", "Hammerhead_II"}
order0 = list(fams)
fams.sort(key=lambda f: (f in HH, order0.index(f)))
NSHOW = 1000 if 1000 in Ns else Ns[len(Ns) // 2]

# 1. recall vs depth, one panel per family, plus a coverage panel
n = len(fams) + 1
ncol = 3
nrow = (n + ncol - 1) // ncol
fig, axs = plt.subplots(nrow, ncol, figsize=(9, 2.3 * nrow), sharex=True)
axs = [a for row in axs for a in row]
ax = axs[0]
ax.plot(Ns, [cov[N] for N in Ns], color=INK, linewidth=2)
ax.set_title("corpus covered by de novo loci", loc="left", fontsize=9)
ax.set_ylim(0, 100)
ax.set_ylabel("% of columns")
for ax, fm in zip(axs[1:], fams):
	for sub, col, ls, name in (("all", BLUE, "-", "all loci"),
			("discarded", AQUA, "--", "discarded by old pipeline")):
		t = [r for r in rec if r["family"] == fm and r["subset"] == sub]
		if not t:
			continue
		x = [int(r["N"]) for r in t]
		ax.plot(x, [float(r["recall_pct"]) for r in t], color=col, linewidth=2,
			linestyle=ls, label=name)
		if sub == "all":
			ax.plot(x, [float(r["chance_recall_pct"]) for r in t], color=GRAY,
				linewidth=1.5, label="chance (random offsets)")
	nl = [r for r in rec if r["family"] == fm and r["subset"] == "all"][0]["loci"]
	ax.set_title("%s%s (%s loci)" % (fm, " [HH]" if fm in HH else "", nl),
		loc="left", fontsize=9)
	ax.set_ylim(0, 100)
for ax in axs[n:]:
	ax.axis("off")
for ax in axs:
	ax.set_xscale("log")
for ax in axs[-ncol:]:
	ax.set_xlabel("top N motifs by de novo score")
axs[1].legend(frameon=False, fontsize=7, loc="lower right")
fig.suptitle("Recall of CM loci (>= 50% overlap, same strand) vs number of de novo motifs kept",
	x=0.01, ha="left", fontsize=11, color=INK)
fig.tight_layout()
fig.savefig(os.path.join(D, "fig1_recall_vs_depth.png"))
plt.close(fig)

# 2. recall by CM bit score at NSHOW (weak CM hit ~ more diverged)
bins = []
for r in sc:
	if r["score_bin"] not in bins:
		bins.append(r["score_bin"])
fig, ax = plt.subplots(figsize=(8, 3.8))
w = 0.8 / len(bins)
for bi, b in enumerate(bins):
	for fi, fm in enumerate(fams):
		t = [r for r in sc if int(r["N"]) == NSHOW and r["family"] == fm
			and r["score_bin"] == b]
		if not t:
			continue
		x = fi + (bi - (len(bins) - 1) / 2) * w
		ax.bar(x, float(t[0]["recall_pct"]), width=w * 0.9, color=SEQ[bi],
			label="CM score %s bits" % b if fi == 0 or not ax.get_legend_handles_labels()[1].count("CM score %s bits" % b) else None)
		ax.plot([x - w * 0.4, x + w * 0.4], [float(t[0]["chance_recall_pct"])] * 2,
			color=INK, linewidth=1.2)
		if int(t[0]["loci"]) < 20:
			ax.text(x, float(t[0]["recall_pct"]) + 2, "n=%s" % t[0]["loci"],
				ha="center", fontsize=6, color=INK2)
handles, labels = ax.get_legend_handles_labels()
seen = {}
for h, l in zip(handles, labels):
	seen.setdefault(l, h)
ax.legend(seen.values(), seen.keys(), frameon=False, fontsize=7, ncol=4,
	loc="upper center", bbox_to_anchor=(0.5, 1.13))
ax.set_xticks(range(len(fams)))
ax.set_xticklabels([f.replace("_NCBI_2_10", "") + ("\n[HH]" if f in HH else "")
	for f in fams], fontsize=8)
ax.set_ylim(0, 105)
ax.set_ylabel("% of CM loci recovered")
ax.set_title("Recall by CM bit score, top %d motifs (black tick = chance); weak score ~ diverged"
	% NSHOW, loc="left", fontsize=9, color=INK, pad=24)
fig.tight_layout()
fig.savefig(os.path.join(D, "fig2_recall_by_cm_score.png"))
plt.close(fig)

# 3. what de novo loci land on, by depth
cats = [("sense_pct", BLUE, "on a CM locus, same strand"),
	("antisense_pct", ORANGE, "on a CM locus, opposite strand"),
	("cm_element_elsewhere_pct", AQUA, "element has a CM hit elsewhere"),
	("no_cm_on_element_pct", GRAY, "element has no CM hit")]
fig, ax = plt.subplots(figsize=(8, 0.45 * len(Ns) + 1.6))
for i, r in enumerate(side):
	left = 0
	for k, col, name in cats:
		v = float(r[k])
		ax.barh(i, v, left=left, color=col, height=0.7, edgecolor="white",
			linewidth=1.5, label=name if i == 0 else None)
		left += v
	ax.text(101, i, "%s loci, %.0f%% of corpus" % (format(int(r["denovo_loci"]), ","),
		float(r["coverage_pct"])), va="center", fontsize=7, color=INK2)
	ax.plot([float(r["chance_sense_pct"])] * 2, [i - 0.35, i + 0.35], color=INK,
		linewidth=1.5)
ax.set_yticks(range(len(side)))
ax.set_yticklabels(["top %s" % format(int(r["N"]), ",") for r in side])
ax.invert_yaxis()
ax.set_xlim(0, 140)
ax.set_xticks([0, 20, 40, 60, 80, 100])
ax.set_xlabel("% of de novo loci (black tick: same-strand share expected by chance)")
ax.legend(frameon=False, fontsize=7, ncol=2, loc="upper center",
	bbox_to_anchor=(0.4, -0.25 if len(Ns) < 6 else -0.18))
ax.set_title("Where de novo loci land", loc="left", fontsize=10, color=INK)
fig.tight_layout()
fig.savefig(os.path.join(D, "fig3_denovo_loci_breakdown.png"))
plt.close(fig)

# markdown tables
md = ["# De novo loci vs small-2026-11-06.cm loci", "",
	"Rough sanity check from existing outputs. De novo loci = merged instances of "
	"the top N motifs by CM-free score. Match = >= 50% overlap of the shorter, "
	"same strand. Chance = same de novo loci at random offsets on their elements.",
	"", "## Corpus coverage by depth", "",
	"| top N motifs | de novo loci | median locus nt | corpus covered |",
	"|---|---|---|---|"]
for r in side:
	md.append("| %s | %s | %s | %.1f%% |" % (format(int(r["N"]), ","),
		format(int(r["denovo_loci"]), ","), r["median_len"], float(r["coverage_pct"])))
for N in [x for x in (300, 1000, 3000) if x in Ns]:
	md += ["", "## Recall of CM loci, top %s motifs (%.1f%% of corpus covered)" % (
		format(N, ","), cov[N]), "",
		"| family | loci | recall | chance | antisense only | discarded: loci | discarded: recall |",
		"|---|---|---|---|---|---|---|"]
	for fm in fams:
		a = [r for r in rec if int(r["N"]) == N and r["family"] == fm and r["subset"] == "all"]
		d = [r for r in rec if int(r["N"]) == N and r["family"] == fm and r["subset"] == "discarded"]
		if not a:
			continue
		a = a[0]
		md.append("| %s%s | %s | %.0f%% | %.0f%% | %.0f%% | %s | %s |" % (fm,
			" (HH)" if fm in HH else "", a["loci"], float(a["recall_pct"]),
			float(a["chance_recall_pct"]), float(a["antisense_only_pct"]),
			d[0]["loci"] if d else "-", "%.0f%%" % float(d[0]["recall_pct"]) if d else "-"))
md += ["", "## Recall by CM bit score, top %s motifs" % format(NSHOW, ","), "",
	"| family | " + " | ".join("%s bits" % b for b in bins) + " |",
	"|---|" + "---|" * len(bins)]
for fm in fams:
	cells = []
	for b in bins:
		t = [r for r in sc if int(r["N"]) == NSHOW and r["family"] == fm and r["score_bin"] == b]
		cells.append("%.0f%% (n=%s; chance %.0f%%)" % (float(t[0]["recall_pct"]),
			t[0]["loci"], float(t[0]["chance_recall_pct"])) if t else "-")
	md.append("| %s | %s |" % (fm, " | ".join(cells)))
md += ["", "## Where de novo loci land", "",
	"| top N | same-strand CM locus | chance | opposite strand | CM elsewhere on element | element without CM hit |",
	"|---|---|---|---|---|---|"]
for r in side:
	md.append("| %s | %.0f%% | %.0f%% | %.0f%% | %.0f%% | %.0f%% |" % (format(int(r["N"]), ","),
		float(r["sense_pct"]), float(r["chance_sense_pct"]), float(r["antisense_pct"]),
		float(r["cm_element_elsewhere_pct"]), float(r["no_cm_on_element_pct"])))
md += ["", "## De novo loci by element family, top %s motifs" % format(NSHOW, ","), "",
	"| element family | de novo loci | same-strand CM | opposite strand | element without CM hit |",
	"|---|---|---|---|---|"]
for r in [r for r in ef if int(r["N"]) == NSHOW]:
	md.append("| %s | %s | %.0f%% | %.0f%% | %.0f%% |" % (r["element_family"],
		format(int(r["denovo_loci"]), ","), float(r["sense_pct"]),
		float(r["antisense_pct"]), float(r["no_cm_pct"])))
md += ["", "Figures: fig1_recall_vs_depth.png, fig2_recall_by_cm_score.png, "
	"fig3_denovo_loci_breakdown.png"]
open(os.path.join(D, "summary.md"), "w").write("\n".join(md) + "\n")
print("plots and summary.md written to", D)
