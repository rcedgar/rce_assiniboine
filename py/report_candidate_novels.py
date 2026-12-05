#!/usr/bin/env python3
"""Report candidate novel elements from merge_tsvs_circles_dAg_rdrp_rbz.tsv.

Usage:
  report_candidate_novels.py merged.tsv outdir

Writes to outdir (all columns of merged TSV, '*' = missing):
  ambi_rbz_no_orf.tsv        cm hit both strands, no dAg, no RdRp;
                             sort by cm_plus_evalue + cm_minus_evalue
  dAg_missing_one_rbz.tsv    dAg_hmm_evalue < 1e-5, cm hit on exactly one strand;
                             sort by dAg_hmm_evalue + cm evalue
  dAg_missing_both_rbzs.tsv  dAg_hmm_evalue < 1e-5, no cm hit;
                             sort by dAg_hmm_evalue
  rdrp_missing_one_rbz.tsv   RdRp hit, cm hit on exactly one strand;
                             sort by dAg_hmm_evalue (0 if no dAg) + cm evalue
  rdrp_missing_both_rbzs.tsv RdRp hit, no cm hit; input order
"""

import sys

DAG_MAX_EVALUE = 1e-5


def ev(x):
    return 0.0 if x == "*" else float(x)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    fn_in, outdir = sys.argv[1:]
    with open(fn_in) as f:
        hdr_line = f.readline()
        hdr = hdr_line.rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    ix = {name: i for i, name in enumerate(hdr)}
    i_dag = ix["dAg_hmm_evalue"]
    i_rdrp = ix["rdrp_aaseq_strand"]
    i_cmp = ix["cm_plus_evalue"]
    i_cmm = ix["cm_minus_evalue"]

    outs = {name: [] for name in (
        "ambi_rbz_no_orf", "dAg_missing_one_rbz", "dAg_missing_both_rbzs",
        "rdrp_missing_one_rbz", "rdrp_missing_both_rbzs")}

    for r in rows:
        has_dag = r[i_dag] != "*"
        good_dag = has_dag and float(r[i_dag]) < DAG_MAX_EVALUE
        has_rdrp = r[i_rdrp] != "*"
        has_p = r[i_cmp] != "*"
        has_m = r[i_cmm] != "*"
        n_cm = int(has_p) + int(has_m)
        cm_sum = ev(r[i_cmp]) + ev(r[i_cmm])
        dag_ev = ev(r[i_dag])

        if n_cm == 2 and not has_dag and not has_rdrp:
            outs["ambi_rbz_no_orf"].append((cm_sum, r))
        if good_dag and n_cm == 1:
            outs["dAg_missing_one_rbz"].append((dag_ev + cm_sum, r))
        if good_dag and n_cm == 0:
            outs["dAg_missing_both_rbzs"].append((dag_ev, r))
        if has_rdrp and n_cm == 1:
            outs["rdrp_missing_one_rbz"].append((dag_ev + cm_sum, r))
        if has_rdrp and n_cm == 0:
            outs["rdrp_missing_both_rbzs"].append((0.0, r))

    for name, recs in outs.items():
        recs.sort(key=lambda t: t[0])  # stable: ties keep input order
        with open(f"{outdir}/{name}.tsv", "w") as f:
            f.write(hdr_line)
            for _, r in recs:
                f.write("\t".join(r) + "\n")
        sys.stderr.write(f"{name}\t{len(recs)}\n")


if __name__ == "__main__":
    main()
