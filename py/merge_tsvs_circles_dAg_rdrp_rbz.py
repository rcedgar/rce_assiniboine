#!/usr/bin/env python3
"""Merge dAg / RdRp / ribozyme (cmsearch) TSVs for contigs labeled 'circle'.

Usage:
  merge_tsvs_circles_dAg_rdrp_rbz.py label_circle.tsv dAg.tsv rdrp.tsv cmsearch.tsv [runinfo.tsv] > out.tsv

Selects contigs with class 'circle' in label_circle.tsv (no header: label<TAB>class)
that have at least one record in any of the three annotation TSVs (each with a
header line, contig label in column 1). Output: one row per contig, columns from
each TSV in order; '*' for missing records.

dAg TSV may have several hits per contig: the hit with lowest e-value
(dAg_hmm_evalue) is kept and dAg_nhits gives the number of hit rows.
RdRp and cmsearch TSVs must have at most one row per contig.

Optional runinfo.tsv (SRA run info, header, acc in column 1): its columns,
except readlength and megabases, are appended, joined on the run accession
(contig label with the final _N removed).
"""

import sys


def read_tsv(fn):
    with open(fn) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    for r in rows:
        assert len(r) == len(hdr), f"{fn}: bad row {r}"
    return hdr, rows


def unique_dict(fn, hdr, rows):
    d = {}
    for r in rows:
        assert r[0] not in d, f"{fn}: duplicate label {r[0]}"
        d[r[0]] = r[1:]
    return d


def main():
    if len(sys.argv) not in (5, 6):
        sys.exit(__doc__)
    fn_circ, fn_dag, fn_rdrp, fn_cm = sys.argv[1:5]
    fn_run = sys.argv[5] if len(sys.argv) == 6 else None

    dag_hdr, dag_rows = read_tsv(fn_dag)
    ie = dag_hdr.index("dAg_hmm_evalue") - 1
    dag = {}
    dag_n = {}
    for r in dag_rows:
        lab, vals = r[0], r[1:]
        dag_n[lab] = dag_n.get(lab, 0) + 1
        if lab not in dag or float(vals[ie]) < float(dag[lab][ie]):
            dag[lab] = vals

    rdrp_hdr, rdrp_rows = read_tsv(fn_rdrp)
    rdrp = unique_dict(fn_rdrp, rdrp_hdr, rdrp_rows)
    cm_hdr, cm_rows = read_tsv(fn_cm)
    cm = unique_dict(fn_cm, cm_hdr, cm_rows)

    wanted = set(dag) | set(rdrp) | set(cm)

    run_hdr = []
    run = {}
    if fn_run is not None:
        wanted_accs = set(lab.rsplit("_", 1)[0] for lab in wanted)
        with open(fn_run) as f:
            hdr = f.readline().rstrip("\n").split("\t")
            keep = [i for i, h in enumerate(hdr)
                    if i > 0 and h not in ("readlength", "megabases")]
            run_hdr = [hdr[i] for i in keep]
            for line in f:
                fs = line.rstrip("\n").split("\t")
                if fs[0] not in wanted_accs:
                    continue
                assert len(fs) == len(hdr), f"{fn_run}: bad row {fs}"
                assert fs[0] not in run, f"{fn_run}: duplicate acc {fs[0]}"
                run[fs[0]] = [fs[i] if fs[i] != "" else "*" for i in keep]
    n_run_missing = 0

    out = sys.stdout
    out.write("\t".join(["contig_label"] + dag_hdr[1:] + ["dAg_nhits"]
                        + rdrp_hdr[1:] + cm_hdr[1:] + run_hdr) + "\n")
    nd = len(dag_hdr) - 1
    nr = len(rdrp_hdr) - 1
    nc = len(cm_hdr) - 1
    n_out = n_dag = n_rdrp = n_cm = 0
    with open(fn_circ) as f:
        for line in f:
            lab, cls = line.rstrip("\n").split("\t")
            if cls != "circle" or lab not in wanted:
                continue
            fields = [lab]
            if lab in dag:
                fields += dag[lab] + [str(dag_n[lab])]
                n_dag += 1
            else:
                fields += ["*"] * (nd + 1)
            if lab in rdrp:
                fields += rdrp[lab]
                n_rdrp += 1
            else:
                fields += ["*"] * nr
            if lab in cm:
                fields += cm[lab]
                n_cm += 1
            else:
                fields += ["*"] * nc
            if fn_run is not None:
                acc = lab.rsplit("_", 1)[0]
                if acc in run:
                    fields += run[acc]
                else:
                    fields += ["*"] * len(run_hdr)
                    n_run_missing += 1
            out.write("\t".join(fields) + "\n")
            n_out += 1
    sys.stderr.write(f"{n_out} circle contigs output; with dAg {n_dag}, "
                     f"RdRp {n_rdrp}, rbz {n_cm}, no run info {n_run_missing}\n")


if __name__ == "__main__":
    main()
