#!/bin/bash
# Known-ribozyme rate in the 720 rod-like, dez-length families. The CMs are the
# answer key only: nothing in the selection of these families used them.
set -e
cd "$(dirname "$0")/.."
OUT=dez_rbz_background_null

# doubled, so a ribozyme spanning the circle's origin is still found
awk '/^>/ {if (s) print h"\n"s""s; h=$0; s=""; next} {s=s$0} END {if (s) print h"\n"s""s}' \
    "$OUT/rodfam_members.fa" > "$OUT/rodfam_doubled.fa"
echo "doubled $(grep -c '^>' "$OUT/rodfam_doubled.fa") sequences"

bin/cmsearch -o /dev/null --cpu 40 --tblout "$OUT/rodfam_rbz.tbl" \
    data/small-2026-11-06.cm "$OUT/rodfam_doubled.fa"
echo "cmsearch done"
