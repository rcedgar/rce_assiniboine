#!/bin/bash -e
# 100 random rows of class CLASS (star, invrep, circle) from
# label_circle_sequence_dotbracket_3k.tsv, drawn circular with 20-base
# composition colors, as a static site in big_CLASS_website/.
# Modeled on control_website_w20.bash.

cd "$(dirname "$0")/.."
set -o pipefail

window=20
n=100
cls=${1:?usage: class_website.bash CLASS}
in=big_output/label_circle_sequence_dotbracket_3k.tsv
folds=big_output/${cls}_folds_${n}.tsv
full=big_${cls}_svgs_w${window}
nav=big_${cls}_svgs_w${window}_naview_only
png=big_${cls}_thumbnail_pngs_w${window}
naview=build-linux/rce_naview

if [ ! -x "$naview" ]; then
	echo "class_website.bash: missing $naview" >&2
	exit 1
fi
if [ ! -f "$in" ]; then
	echo "class_website.bash: missing $in" >&2
	exit 1
fi
if ! command -v convert >/dev/null; then
	echo "class_website.bash: convert is missing" >&2
	exit 1
fi

# Columns of $in: label class sequence dotbracket. Seeded shuffle so the
# selection is reproducible. Output columns: label sequence dotbracket.
awk -F'\t' -v cls="$cls" 'NR > 1 && $2 == cls { print $1 "\t" $3 "\t" $4 }' "$in" \
	| shuf -n "$n" --random-source=<(yes) \
	> "$folds"
rows=$(wc -l < "$folds")
if [ "$rows" -ne "$n" ]; then
	echo "class_website.bash: expected $n rows in $folds, found $rows" >&2
	exit 1
fi

rm -rf "$full" "$nav" "$png"
mkdir -p "$full" "$nav" "$png"

"$naview" \
	--circular \
	--color-window "$window" \
	--threads 32 \
	--out-dir "$full" \
	"$folds"

"$naview" \
	--circular \
	--naview-only \
	--color-window "$window" \
	--threads 32 \
	--out-dir "$nav" \
	"$folds"

export png
find "$nav" -name '*.svg' -print0 | xargs -0 -P 32 -n 1 bash -c '
set -e
svg="$1"
stem=$(basename "$svg" .svg)
convert -background white "$svg" \
	-alpha remove \
	-resize 240x \
	"PNG32:$png/$stem.png"
' _

svgs=$(find "$nav" -name '*.svg' | wc -l)
pngs=$(find "$png" -name '*.png' | wc -l)
echo "wrote $pngs thumbnails from $svgs svgs to $png"
if [ "$pngs" -ne "$n" ] || [ "$svgs" -ne "$n" ]; then
	echo "class_website.bash: expected $n svgs and pngs" >&2
	exit 1
fi

python3 py/star_website.py \
	--folds "$folds" \
	--full "$full" \
	--thumbs "$png" \
	--out big_${cls}_website \
	--title "${cls} (${n} random)"
