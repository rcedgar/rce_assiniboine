#!/bin/bash -e
# 200x100 circular thumbnails for the plant ROD dot-brackets, then a score
# for every record from the frozen chamfer classifier. No score cutoff.

cd "$(dirname "$0")/.."
set -e
set -o pipefail

bash bash/build_rce_naview.bash

src=big_avsum_thumbs/dotbracket_data/rna_plant_sras_ROD_dotbracket.tsv
draw=big_avsum_thumbs/misc/ROD_plant_label_seq_ss.tsv
png_dir=big_avsum_thumbs/ROD_plant_thumbs
parts=big_avsum_thumbs/misc/ROD_plant_parts
scores=big_avsum_thumbs/misc/ROD_plant_scores.tsv
out=misc/ROD_plant_thumbs_classify.tsv

if [ ! -f "$src" ]; then
	echo "ROD_plant_thumbs.bash: missing $src" >&2
	exit 1
fi

mkdir -p big_avsum_thumbs/misc misc
: > "$draw"

python3 - "$src" "$draw" <<'PY'
import sys

src, dst = sys.argv[1], sys.argv[2]
n = 0
with open(src, "r", encoding="utf-8", newline="") as handle, open(dst, "w", encoding="utf-8", newline="\n") as out:
    for raw in handle:
        line = raw.rstrip("\r\n")
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) != 4:
            sys.exit("ROD_plant_thumbs.bash: expected label, length, MFE, dotbracket")
        label, length, _mfe, db = fields
        n += 1
        try:
            L = int(length)
        except ValueError:
            sys.exit("ROD_plant_thumbs.bash: length is not an integer: " + label)
        if L < 1 or len(db) != L:
            sys.exit("ROD_plant_thumbs.bash: dotbracket length differs from length: " + label)
        out.write(label + "\t" + ("A" * L) + "\t" + db + "\n")
print(n)
PY

draw_lines=$(wc -l < "$draw")
if [ "$draw_lines" -ne 13195 ]; then
	echo "ROD_plant_thumbs.bash: expected 13195 draw rows, found $draw_lines" >&2
	exit 1
fi

nav=build-linux/rce_naview
png_now=0
if [ -d "$png_dir" ]; then
	png_now=$(find "$png_dir" -name '*.png' ! -name '.*' | wc -l)
fi
if [ "$png_now" -eq 13195 ]; then
	echo "plant thumbnails already complete ($png_now)"
else
	rm -rf "$png_dir" "$parts"
	mkdir -p "$png_dir" "$parts"
	split -d -a 3 -l 4000 --additional-suffix=.tsv "$draw" "$parts/part_"
	for part in "$parts"/part_*.tsv; do
		echo "drawing $part"
		"$nav" --circular --png 200,100 --threads 32 --out-dir "$png_dir" "$part"
	done
fi

png_now=$(find "$png_dir" -name '*.png' ! -name '.*' | wc -l)
echo "wrote $png_now plant thumbnails"
if [ "$png_now" -ne 13195 ]; then
	echo "ROD_plant_thumbs.bash: expected 13195 pngs, found $png_now" >&2
	exit 1
fi

mkdir -p build-linux
g++ -O3 -std=c++17 -Wall -Wextra -pthread \
	-o build-linux/avsun_classifier \
	avsun_classifier/avsun_classifier.cpp \
	image_ascii/image_ascii.cpp

: > "$scores"
./build-linux/avsun_classifier \
	--avsun big_avsum_thumbs/avsun_thumbnails \
	--decoy big_avsum_thumbs/decoy_thumbnails \
	--score-queries "$png_dir" \
	--score-out "$scores"

python3 - "$src" "$scores" "$out" <<'PY'
import sys

src, scores, dst = sys.argv[1], sys.argv[2], sys.argv[3]
by_stem = {}
with open(scores, "r", encoding="utf-8", newline="") as handle:
    for raw in handle:
        line = raw.rstrip("\r\n")
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) != 3:
            sys.exit("ROD_plant_thumbs.bash: score row does not have 3 columns")
        stem, score, precision = fields
        if stem in by_stem:
            sys.exit("ROD_plant_thumbs.bash: duplicate score stem: " + stem)
        by_stem[stem] = (score, precision)

n = 0
with open(src, "r", encoding="utf-8", newline="") as handle, open(dst, "w", encoding="utf-8", newline="\n") as out:
    out.write("label\tlength\tMFE\tscore\testimated_precision\n")
    for raw in handle:
        line = raw.rstrip("\r\n")
        if not line:
            continue
        label, length, mfe, _db = line.split("\t")
        found = by_stem.get(label)
        if found is None:
            sys.exit("ROD_plant_thumbs.bash: no score for " + label)
        score, precision = found
        out.write(label + "\t" + length + "\t" + mfe + "\t" + score + "\t" + precision + "\n")
        n += 1

if n != 13195 or len(by_stem) != 13195:
    sys.exit("ROD_plant_thumbs.bash: expected 13195 scores, wrote %d from %d" % (n, len(by_stem)))
print(n)
PY

echo "wrote $out"
