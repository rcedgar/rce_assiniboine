#!/bin/bash
# Extract ROD contigs from ambi_rbz_no_orf.tsv with cm_plus_evalue+cm_minus_evalue < 1e-6.
# Labels written as original contig label (header with _circle_N and L: fields removed).
# Output in TSV order (sorted by increasing E-value sum). Run from bash/.
set -euo pipefail
d=../merge_tsvs_circles_dAg_rdrp_rbz
awk -F'\t' 'NR>1 && $12+$16 < 1e-6 { print $1 }' $d/ambi_rbz_no_orf.tsv > $d/ambi_rbz_no_orf_lt1e-6.labels
awk 'NR==FNR { order[$1] = FNR; n = FNR; next }
/^>/ { lab = substr($1, 2); sub(/_circle_[0-9]+$/, "", lab); keep = (lab in order); if (keep) cur = lab; next }
keep { seq[cur] = seq[cur] $0 }
END { for (l in order) o[order[l]] = l
      for (i = 1; i <= n; i++) { l = o[i]; if (!(l in seq)) { print "missing " l > "/dev/stderr"; exit 1 }
        print ">" l; print seq[l] } }' \
  $d/ambi_rbz_no_orf_lt1e-6.labels ~/assiniboine/rod/ROD_v1.1.fa > $d/ambi_rbz_no_orf_lt1e-6.fa
grep -c '^>' $d/ambi_rbz_no_orf_lt1e-6.fa
