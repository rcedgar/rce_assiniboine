#!/usr/bin/env bash
# Build vleness and compare it with extract_circular_rna_features on the
# 100-per-family label subset. Also round-trip RNAfold and LSC fixtures.
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
mkdir -p validate_vleness

make -C vleness
bin=vleness/vleness
# Score checks keep every row. The default cutoff is 0.
# The reference is py/vleness_reference.py.
keep=(--minscore -1000)

"$bin" > validate_vleness/usage.txt
"$bin" -h > /dev/null
"$bin" --help > /dev/null
if "$bin" --not-an-option in out > /dev/null 2> validate_vleness/bad_usage.txt; then
    echo "invalid command line exited 0" >&2
    exit 1
fi

python3 - <<'PY'
import sys
sys.path.insert(0, "py")
from vleness_reference import HEADER, ref_row

rows = [
    ("hairpin", "(((...)))"),
    ("bulge", "(.(...))"),
    ("internal", "(.(.).)"),
    ("dots", "......"),
    ("stack", "(((())))"),
]
# A 520 nt imperfect rod: bulges every 3rd pair on one arm and every 4th on
# the other. It is the one row that clears the default cutoff of 0.
rows.append(("rod",
             "".join("(" + ("." if i % 3 == 2 else "") for i in range(200)) +
             "...." +
             "".join(("." if i % 4 == 3 else "") + ")" for i in range(200))))
with open("validate_vleness/quick.tsv", "w", newline="\n") as raw, \
     open("validate_vleness/quick_expected.tsv", "w", newline="\n") as exp:
    exp.write(HEADER + "\n")
    for label, db in rows:
        raw.write("%s\t%s\n" % (label, db))
        exp.write(ref_row(label, db) + "\n")
PY

"$bin" "${keep[@]}" --threads 1 validate_vleness/quick.tsv validate_vleness/quick_vleness.tsv
"$bin" "${keep[@]}" --threads 4 validate_vleness/quick.tsv validate_vleness/quick_threads.tsv
cmp -s validate_vleness/quick_vleness.tsv validate_vleness/quick_threads.tsv
cmp -s validate_vleness/quick_vleness.tsv validate_vleness/quick_expected.tsv
"$bin" validate_vleness/quick.tsv validate_vleness/quick_default.tsv
awk -F '\t' 'NR==1 || $5 >= 0' validate_vleness/quick_expected.tsv > validate_vleness/quick_default_expected.tsv
cmp -s validate_vleness/quick_default.tsv validate_vleness/quick_default_expected.tsv

# RNAfold: full label is cut at the first space, and the energy is stripped.
{
    printf '>bulge extra\n'
    printf 'ACGUACGU\n'
    printf '(.(...)) (-1.20)\n'
} > validate_vleness/rnafold.in
"$bin" "${keep[@]}" --rnafold validate_vleness/rnafold.in validate_vleness/rnafold.tsv
awk 'NR==1 || $1=="bulge"' validate_vleness/quick_expected.tsv > validate_vleness/rnafold_expected.tsv
cmp -s validate_vleness/rnafold.tsv validate_vleness/rnafold_expected.tsv

# LSC has no header. The same circle is scored twice.
bulge_line=$(awk -F '\t' '$1=="bulge" { print; exit }' validate_vleness/quick_expected.tsv)
bulge_db=$(awk -F '\t' '$1=="bulge" { print $2; exit }' validate_vleness/quick.tsv)
{
    printf 'bulge\t-1.20\t%s\t-2.40\t%s\n' "$bulge_db" "$bulge_db"
} > validate_vleness/lsc.in
"$bin" "${keep[@]}" --lsc validate_vleness/lsc.in validate_vleness/lsc.tsv
"$bin" "${keep[@]}" validate_vleness/lsc.in validate_vleness/lsc_auto.tsv
cmp -s validate_vleness/lsc.tsv validate_vleness/lsc_auto.tsv
python3 - "$bulge_line" <<'PY'
import sys
label, length, flat, pct, score = sys.argv[1].split("\t")
open("validate_vleness/lsc_expected.tsv", "w", newline="\n").write(
    "\t".join([label, length, flat, flat, pct, pct, score, score, score]) + "\n"
)
PY
cmp -s validate_vleness/lsc.tsv validate_vleness/lsc_expected.tsv

# A pipe must work: the reader never seeks.
cat validate_vleness/quick.tsv | "$bin" "${keep[@]}" /dev/stdin validate_vleness/stdin.tsv
cmp -s validate_vleness/stdin.tsv validate_vleness/quick_expected.tsv

# A first row that is not a dot-bracket is a header. A later bad structure
# is a warning, and --maxerror 0 stops the run after writing accepted rows.
printf 'name\tfold\nok\t((...))\n' > validate_vleness/header.tsv
"$bin" "${keep[@]}" validate_vleness/header.tsv validate_vleness/header.out
cmp -s validate_vleness/header.out \
    <(printf 'label\tlength\tflatness\tpct_bulge\tS\n%s\n' "$(python3 py/vleness_reference.py ok '((...))')")
printf 'good\t((.))\nbad\t((.)\n' > validate_vleness/warn.tsv
set +e
"$bin" "${keep[@]}" --maxerror 0 --log validate_vleness/warn.log \
    validate_vleness/warn.tsv validate_vleness/warn.out \
    > /dev/null 2> validate_vleness/warn.err
warn_status=$?
set -e
if [[ "$warn_status" -eq 0 ]]; then
    echo "maxerror 0 exited 0" >&2
    exit 1
fi
cmp -s validate_vleness/warn.out \
    <(printf 'label\tlength\tflatness\tpct_bulge\tS\n%s\n' "$(python3 py/vleness_reference.py good '((.))')")
grep -q $'^warning\tbad\t' validate_vleness/warn.err
grep -q $'^fatal\t' validate_vleness/warn.err
grep -q $'^start\t' validate_vleness/warn.log
grep -q $'^warning\tbad\t' validate_vleness/warn.log
grep -q $'^fatal\t' validate_vleness/warn.log
grep -q $'^finish\t' validate_vleness/warn.log
if "$bin" --rnafold --tsv 1,2 a b > /dev/null 2>&1; then
    echo "--rnafold and --tsv were accepted together" >&2
    exit 1
fi

awk -F '\t' '
{
    sub(/\r$/, "")
}
NR == FNR {
    if (!($0 in order)) {
        n += 1
        order[$0] = n
    }
    next
}
($1 in order) && !seen[$1]++ {
    rows[order[$1]] = $0
    found += 1
}
END {
    if (found != n) {
        printf "found %d of %d labels\n", found + 0, n + 0 > "/dev/stderr"
        exit 1
    }
    for (i = 1; i <= n; i++) {
        print rows[i]
    }
}
' big_output/control_labels_100_per_family.txt \
  big_output/controls_label_seq_ss.tsv \
  > validate_vleness/input.tsv

"$bin" "${keep[@]}" --tsv 1,3 --threads 4 \
    validate_vleness/input.tsv \
    validate_vleness/vleness.tsv

python3 - <<'PY'
import sys
sys.path.insert(0, "py")
from vleness_reference import HEADER, ref_row

with open("validate_vleness/input.tsv", "r", encoding="utf-8", newline="") as inp, \
     open("validate_vleness/python.tsv", "w", encoding="utf-8", newline="\n") as out:
    out.write(HEADER + "\n")
    for line in inp:
        line = line.rstrip("\n").rstrip("\r")
        if not line:
            continue
        label, _sequence, dot_bracket = line.split("\t")
        out.write(ref_row(label, dot_bracket) + "\n")
PY

if cmp -s validate_vleness/vleness.tsv validate_vleness/python.tsv; then
    rows=$(wc -l < validate_vleness/vleness.tsv)
    {
        echo "identical"
        echo "rows ${rows}"
    } > validate_vleness/summary.txt
else
    {
        echo "mismatch"
        diff -u validate_vleness/python.tsv validate_vleness/vleness.tsv | head -n 40
    } > validate_vleness/summary.txt
    exit 1
fi
