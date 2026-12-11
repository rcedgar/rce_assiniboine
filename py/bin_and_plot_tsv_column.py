#!/usr/bin/python3

import sys
import argparse
import numpy as np
import matplotlib
import matplotlib.pyplot as plt

AP = argparse.ArgumentParser()
AP.add_argument("--input", required=False, default="/dev/stdin", help="Input (tsv)")
AP.add_argument("--tsv", required=False, default=None, help="Output (tsv)")
AP.add_argument("--plot", required=False, default=None, help="Output (figure)")
AP.add_argument("--bins", required=False, default=100, type=int)
AP.add_argument("--ploth", required=False, default=2, type=float)
AP.add_argument("--plotw", required=False, default=3, type=float)
AP.add_argument("--barw", required=False, default=1, type=float)
AP.add_argument("--field", required=False, default=1, type=int, help="Field nr. (default 1)")
AP.add_argument("--minx", required=True, type=float, help="Min value")
AP.add_argument("--dx", required=True, type=float, help="Bin width")
AP.add_argument("--title", required=False, help="Plot title")
AP.add_argument("--logscale", required=False, action="store_true", help="Log scale y axis")
Args = AP.parse_args()

matplotlib.use("Agg")

fld_nr = Args.field - 1
nr_bins = Args.bins
minx = Args.minx
dx = Args.dx
maxx = minx + dx*nr_bins

v = []
for line in open(Args.input):
	flds = line[:-1].split('\t')
	try:
		x = float(flds[fld_nr])
	except:
		continue
	if x < minx or x > maxx:
		continue
	v.append(x)

edges = []
edge = minx
for i in range(nr_bins+1):
	edges.append(edge)
	edge += dx

arr = np.array(v, dtype=float)
h, _ = np.histogram(arr, edges)

# Normalize histogram
PDF = h/(np.sum(h)*np.diff(edges))

if not Args.tsv is None:
	with open(Args.tsv, "w") as ftsv:
		for i in range(nr_bins):
			n = h[i]
			P = PDF[i]
			edge = edges[i]
			ftsv.write("%.3g\t%d\t%.4g\n" % (edge, n, P))

def set_size(w, h, ax=None):
	""" w, h: width, height in inches """
	if not ax: ax=plt.gca()
	l = ax.figure.subplotpars.left
	r = ax.figure.subplotpars.right
	t = ax.figure.subplotpars.top
	b = ax.figure.subplotpars.bottom
	figw = float(w)/(r-l)
	figh = float(h)/(t-b)
	ax.figure.set_size_inches(figw, figh)

if not Args.plot is None:
	plt.bar(edges[:-1], h, width=Args.barw)
	if Args.logscale:
		plt.yscale('log')
	set_size(Args.plotw, Args.ploth)
	sys.stderr.write(Args.plot + '\n')
	if Args.title:
		plt.title(Args.title)
	else:
		plt.title(f"Histogram of {Args.input}")
	plt.tight_layout()
	plt.savefig(Args.plot)
