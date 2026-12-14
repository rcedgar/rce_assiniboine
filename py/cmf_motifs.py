#!/usr/bin/env python3
"""Collect CMfinder motifs from a Stage 2 run dir (claude_plans/cmfinder_denovo.md).

For every group's final motifs (gNNNNNN.motifs.txt), reads the Stockholm file,
runs `cmfinder04 --summarize`, and maps each instance (#=GS name DE a..b score)
from fragment coordinates back to element coordinates. Each instance's
ungapped aligned sequence is checked against the group FASTA. For the
shuffled-group null (cmf_w11_null) every instance "mismatches" by design: the
run used shuffled copies of the same members, so only the check differs; the
lengths, and so the coordinate mapping, are unchanged.

Usage: cmf_motifs.py RUN_DIR GROUP_FA_DIR members.tsv index.tsv OUT_PREFIX
       [--flank 50] [--threads 32]
Writes OUT_PREFIX.motifs.tsv and OUT_PREFIX.instances.tsv.
motif ids are GROUP.SUFFIX, e.g. g000123.h1_2.
"""
import argparse
import glob
import multiprocessing as mp
import os
import subprocess

import cmf_lib

SUMMARIZE = os.path.expanduser("~/.conda/envs/std/bin/cmfinder04")
FIELDS = ["Num", "Weight", "Len", "Score", "Entropy", "MI", "BP", "BP.org",
	"Seq_id", "Energy", "GC", "Conserved_pos", "Conf_bp", "Del_bp"]

G = {}


def read_sto(path):
	de, rows, ss = {}, {}, []
	for line in open(path):
		if line.startswith("#=GS ") and " DE " in line:
			name, rest = line[5:].split(" DE ", 1)
			name = name.strip()
			rng, score = rest.split()
			a, b = rng.split("..")
			de[name] = (int(a), int(b), float(score))
		elif line.startswith("#=GC SS_cons"):
			ss.append(line.split()[2])
		elif line.startswith("#") or line.startswith("//") or not line.strip():
			continue
		else:
			name, seq = line.split()
			rows[name] = rows.get(name, "") + seq
	return de, rows, "".join(ss)


def one_group(gdir):
	g = os.path.basename(gdir)
	lst = os.path.join(gdir, g + ".motifs.txt")
	if not os.path.exists(lst):
		return g, [], [], 0
	fa = cmf_lib.read_fasta(os.path.join(G["fa_dir"], g[:4], g + ".fa"))
	fa = {k.split("|")[0]: v for k, v in fa.items()}
	mrows, irows, bad = [], [], 0
	for mf in open(lst).read().split():
		path = os.path.join(gdir, mf)
		suffix = mf.split(".motif.")[-1]
		mid = g + "." + suffix
		de, rows, ss = read_sto(path)
		out = subprocess.run([SUMMARIZE, "--summarize", path],
			capture_output=True, text=True).stdout
		summ = {}
		for tok in out.split():
			if "=" in tok:
				k, v = tok.split("=", 1)
				summ[k] = v
		npairs = ss.count("<")
		elems = set()
		for name, (a, b, score) in de.items():
			key, loc = name.split("|")
			sid, iv, mstrand = loc.split(":")
			ms, me = (int(x) for x in iv.split("-"))
			L = G["L"][sid]
			ungapped = rows[name].replace("-", "").replace(".", "").upper()
			ungapped = ungapped.replace("U", "T")
			if fa[key][a - 1:b].upper() != ungapped:
				bad += 1
			lo, hi, st = cmf_lib.fragment_to_element(L, ms, me, mstrand,
				G["flank"], a, b)
			elems.add(sid)
			irows.append((mid, sid, lo, hi, st, score))
		mrows.append([mid, g, path, len(de), len(elems), len(ss), npairs]
			+ [summ.get(k, "NA") for k in FIELDS])
	return g, mrows, irows, bad


def main():
	p = argparse.ArgumentParser()
	p.add_argument("run_dir")
	p.add_argument("fa_dir")
	p.add_argument("members")
	p.add_argument("index")
	p.add_argument("out")
	p.add_argument("--flank", type=int, default=50)
	p.add_argument("--threads", type=int, default=32)
	a = p.parse_args()
	byid, _ = cmf_lib.read_index(a.index)
	G["L"] = {k: v[1] for k, v in byid.items()}
	G["fa_dir"] = a.fa_dir
	G["flank"] = a.flank
	gdirs = sorted(d for d in glob.glob(os.path.join(a.run_dir, "g*", "g*"))
		if os.path.exists(os.path.join(d, "done")))
	om = open(a.out + ".motifs.tsv", "w")
	om.write("\t".join(["motif", "group", "path", "n_inst", "n_elem", "alen",
		"n_pairs_cons"] + FIELDS) + "\n")
	oi = open(a.out + ".instances.tsv", "w")
	oi.write("motif\telement\tstart\tend\tstrand\tcmf_score\n")
	nm = ni = nbad = 0
	with mp.Pool(a.threads) as pool:
		for g, mrows, irows, bad in pool.imap_unordered(one_group, gdirs,
				chunksize=8):
			for r in mrows:
				om.write("\t".join(str(x) for x in r) + "\n")
			for r in irows:
				oi.write("%s\t%s\t%d\t%d\t%s\t%.2f\n" % r)
			nm += len(mrows)
			ni += len(irows)
			nbad += bad
	om.close()
	oi.close()
	print("groups %d, motifs %d, instances %d, sequence mismatches %d" % (
		len(gdirs), nm, ni, nbad))


if __name__ == "__main__":
	main()
