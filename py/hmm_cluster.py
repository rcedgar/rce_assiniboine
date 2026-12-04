#!/usr/bin/env python3
"""Iterative cluster -> align -> HMM -> remove-hits driver.

Each iteration N:
  usearch -cluster_fast seqsN.fa -id ID -uc iterN.uc
  biggest cluster -> bigN.fa
  muscle5 -align bigN.fa -output bigN.afa
  hmmbuild bigN.hmm bigN.afa
  hmmsearch --tblout bigN.tbl bigN.hmm seqsN.fa
  if --seed_evalue: seedN.fa = bigN members + bigN hits with E < --seed_evalue,
      then muscle/hmmbuild/hmmsearch again -> seedN.afa, seedN.hmm, seedN.tbl
  seqs(N+1).fa = seqsN.fa - {seed seqs} - {final-HMM hits with E < --evalue}

Stops when no sequences remain, the biggest cluster is smaller than
--min_cluster_size, or --max_iters is reached.
"""

import argparse
import os
import subprocess
import sys


def read_fasta(fn):
    recs = []
    label = None
    seq = []
    with open(fn) as f:
        for line in f:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if label is not None:
                    recs.append((label, "".join(seq)))
                label = line[1:]
                seq = []
            elif line:
                seq.append(line.strip())
    if label is not None:
        recs.append((label, "".join(seq)))
    return recs


def write_fasta(fn, recs):
    with open(fn, "w") as f:
        for label, seq in recs:
            f.write(">" + label + "\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i + 80] + "\n")


def run(cmd, log_fn):
    sys.stderr.write("  $ " + " ".join(cmd) + "\n")
    with open(log_fn, "w") as log:
        rc = subprocess.call(cmd, stdout=log, stderr=subprocess.STDOUT)
    if rc != 0:
        sys.exit("ERROR rc=%d from %s, see %s" % (rc, cmd[0], log_fn))


def parse_uc_clusters(uc_fn):
    """Return dict centroid -> list of member labels (centroid first)."""
    clusters = {}
    with open(uc_fn) as f:
        for line in f:
            fs = line.rstrip("\n").split("\t")
            if fs[0] == "S":
                clusters.setdefault(fs[8], []).insert(0, fs[8])
            elif fs[0] == "H":
                clusters.setdefault(fs[9], []).append(fs[8])
    return clusters


def parse_tblout(tbl_fn):
    """Return dict target -> full-sequence E-value."""
    hits = {}
    with open(tbl_fn) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fs = line.split()
            if len(fs) < 5:
                continue
            e = float(fs[4])
            if fs[0] not in hits or e < hits[fs[0]]:
                hits[fs[0]] = e
    return hits


def main():
    ap = argparse.ArgumentParser(
        description="Iterative cluster/align/hmmbuild/hmmsearch, removing hits each round.")
    ap.add_argument("--input", required=True, help="Input FASTA")
    ap.add_argument("--outdir", required=True, help="Output directory")
    ap.add_argument("--id", type=float, default=0.9, help="usearch -cluster_fast identity (default 0.9)")
    ap.add_argument("--evalue", type=float, default=1e-9,
                    help="Remove sequences with full-seq E-value below this (default 1e-9)")
    ap.add_argument("--seed_evalue", type=float, default=None,
                    help="If set, add hits to the first HMM with E below this to the cluster, "
                         "re-align and build a second HMM (seedN) used for removal")
    ap.add_argument("--min_cluster_size", type=int, default=2,
                    help="Stop when biggest cluster is smaller than this (default 2)")
    ap.add_argument("--max_iters", type=int, default=1000, help="Max iterations (default 1000)")
    ap.add_argument("--label_words", type=int, default=1,
                    help="Relabel each sequence to its first N header words joined by '_' (default 1)")
    ap.add_argument("--Z", type=float, default=None,
                    help="hmmsearch -Z (fixed db size, so E-values are comparable across iterations)")
    ap.add_argument("--threads", type=int, default=8, help="Threads for usearch/muscle/hmmsearch")
    ap.add_argument("--keep_members", action="store_true",
                    help="Do not force-remove seed sequences that the final HMM failed to hit")
    ap.add_argument("--usearch", default="usearch")
    ap.add_argument("--muscle", default="muscle5")
    ap.add_argument("--hmmbuild", default="hmmbuild")
    ap.add_argument("--hmmsearch", default="hmmsearch")
    ap.add_argument("--usearch_args", default="", help="Extra args for usearch (space-separated)")
    ap.add_argument("--muscle_args", default="", help="Extra args for muscle (space-separated)")
    ap.add_argument("--hmmbuild_args", default="", help="Extra args for hmmbuild (space-separated)")
    ap.add_argument("--hmmsearch_args", default="", help="Extra args for hmmsearch (space-separated)")
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    od = a.outdir
    T = str(a.threads)

    # Relabel to unique first-N-words labels
    recs = []
    seen = set()
    with open(os.path.join(od, "label_to_header.tsv"), "w") as f:
        for hdr, seq in read_fasta(a.input):
            lab = "_".join(hdr.split()[:a.label_words])
            if lab in seen:
                sys.exit("ERROR duplicate label '%s', try larger --label_words" % lab)
            seen.add(lab)
            recs.append((lab, seq))
            f.write(lab + "\t" + hdr + "\n")

    summary = open(os.path.join(od, "summary.tsv"), "w")
    summary.write("iter\tnseqs\tnclusters\tbig_size\tbig_centroid\tseed_size\tnhits\tnremoved\tnremaining\n")
    summary.flush()
    assign = open(os.path.join(od, "assignments.tsv"), "w")
    assign.write("label\titer\thow\tevalue\n")
    assign.flush()
    all_hmm = open(os.path.join(od, "all.hmm"), "w")

    it = 1
    seqs_fn = os.path.join(od, "seqs%d.fa" % it)
    write_fasta(seqs_fn, recs)

    while recs and it <= a.max_iters:
        sys.stderr.write("iter %d: %d seqs\n" % (it, len(recs)))
        p = lambda s: os.path.join(od, s % it)

        run([a.usearch, "-cluster_fast", seqs_fn, "-id", str(a.id), "-uc", p("iter%d.uc"),
             "-threads", T] + a.usearch_args.split(), p("iter%d.usearch.log"))
        clusters = parse_uc_clusters(p("iter%d.uc"))
        members = max(clusters.values(), key=len)
        if len(members) < a.min_cluster_size:
            sys.stderr.write("biggest cluster size %d < %d, stopping\n"
                             % (len(members), a.min_cluster_size))
            break

        seqd = dict(recs)

        def build_and_search(name, labels):
            # FASTA -> muscle -> hmmbuild -> hmmsearch vs seqsN; returns hits
            pre = os.path.join(od, name)
            write_fasta(pre + ".fa", [(m, seqd[m]) for m in labels])
            run([a.muscle, "-align", pre + ".fa", "-output", pre + ".afa", "-threads", T]
                + a.muscle_args.split(), pre + ".muscle.log")
            run([a.hmmbuild, "-n", name, "--cpu", T] + a.hmmbuild_args.split()
                + [pre + ".hmm", pre + ".afa"], pre + ".hmmbuild.log")
            cmd = [a.hmmsearch, "--cpu", T, "--tblout", pre + ".tbl", "-E", "10"]
            if a.Z is not None:
                cmd += ["-Z", str(a.Z)]
            cmd += a.hmmsearch_args.split() + [pre + ".hmm", seqs_fn]
            run(cmd, pre + ".hmmsearch.log")
            return parse_tblout(pre + ".tbl")

        hits = build_and_search("big%d" % it, members)
        final = "big%d" % it
        seed = list(members)
        if a.seed_evalue is not None:
            # Second seed: cluster members + strong hits to the first HMM
            mset = set(members)
            extra = sorted([l for l, e in hits.items() if e < a.seed_evalue and l not in mset],
                           key=lambda l: hits[l])
            seed = members + extra
            final = "seed%d" % it
            hits = build_and_search(final, seed)
        with open(os.path.join(od, final + ".hmm")) as f:
            all_hmm.write(f.read())
        all_hmm.flush()

        remove = {}
        if not a.keep_members:
            for m in seed:
                remove[m] = ("seed", hits.get(m, float("nan")))
        nhits = 0
        for lab, e in hits.items():
            if e < a.evalue:
                nhits += 1
                if lab not in remove:
                    remove[lab] = ("hit", e)
        if not remove:
            sys.stderr.write("nothing removed, stopping\n")
            break
        for lab, (how, e) in sorted(remove.items(), key=lambda x: x[1][1]):
            assign.write("%s\t%d\t%s\t%.3g\n" % (lab, it, how, e))
        assign.flush()

        recs = [r for r in recs if r[0] not in remove]
        summary.write("%d\t%d\t%d\t%d\t%s\t%d\t%d\t%d\t%d\n" % (
            it, len(seqd), len(clusters), len(members), members[0], len(seed),
            nhits, len(remove), len(recs)))
        summary.flush()

        it += 1
        seqs_fn = os.path.join(od, "seqs%d.fa" % it)
        write_fasta(seqs_fn, recs)

    write_fasta(os.path.join(od, "remaining.fa"), recs)
    sys.stderr.write("done, %d sequences remaining\n" % len(recs))


if __name__ == "__main__":
    main()
