#!/bin/bash
# Classify ROD contigs as circle / invrep / star from L: link fields in FASTA headers.
#   circle: L:-:N:- L:+:N:+        (end -> start)
#   invrep: L:-:N:+ and/or L:+:N:- (end -> revcomp of start)
#   star:   all four links
# Output: ../big_output/label_circle.tsv  (label<TAB>class), label = header with _circle_N removed
set -euo pipefail
mkdir -p ../big_output
grep '^>' ~/assiniboine/rod/ROD_v1.1.fa \
| awk 'BEGIN { OFS="\t" }
{
  lab = substr($1, 2)
  if (lab !~ /_circle_[0-9]+$/) { print "bad label " lab > "/dev/stderr"; exit 1 }
  sub(/_circle_[0-9]+$/, "", lab)
  same = 0; inv = 0
  for (i = 3; i <= NF; i++) {
    split($i, a, ":")
    if (a[1] != "L") { print "bad field " $i > "/dev/stderr"; exit 1 }
    if (a[2] == a[4]) same++; else inv++
  }
  if (same == 2 && inv == 2) c = "star"
  else if (same == 2 && inv == 0) c = "circle"
  else if (same == 0 && inv >= 1) c = "invrep"
  else { print "unexpected links " $0 > "/dev/stderr"; exit 1 }
  print lab, c
}' > ../big_output/label_circle.tsv
cut -f2 ../big_output/label_circle.tsv | sort | uniq -c
