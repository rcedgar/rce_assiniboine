#!/bin/bash -e
# Circular naview site for sequences with a ribozyme on both strands.
# Each sequence page shows the plain Naview graph beside a Jupiter plot.

cd "$(dirname "$0")/.."
set -o pipefail

draw=big_avsum_thumbs/website/draw.tsv
svg=big_avsum_thumbs/website/svg
png=big_avsum_thumbs/website/png
naview=build-linux/rce_naview

bash bash/build_rce_naview.bash

if ! command -v convert >/dev/null; then
	echo "avsum_paired_rbz_website.bash: convert is missing" >&2
	exit 1
fi

python3 py/avsum_paired_rbz_website.py prepare

if [ ! -f "$draw" ]; then
	echo "avsum_paired_rbz_website.bash: missing $draw" >&2
	exit 1
fi

mkdir -p "$svg" "$png"

"$naview" \
	--circular \
	--naview-only \
	--colors black \
	--threads 32 \
	--out-dir "$svg" \
	"$draw"

python3 py/avsum_paired_rbz_website.py jupiter

export png
find "$svg" -name '*.svg' -print0 | xargs -0 -P 32 -n 1 bash -c '
set -e
svg="$1"
stem=$(basename "$svg" .svg)
out="$png/$stem.png"
if [ -f "$out" ] && [ "$out" -nt "$svg" ]; then
	exit 0
fi
tmp="$png/.$stem.$$.png"
trap "rm -f \"\$tmp\"" EXIT
convert -background white "$svg" \
	-alpha remove \
	-resize 240x \
	"PNG32:$tmp"
mv "$tmp" "$out"
trap - EXIT
' _

svgs=$(find "$svg" -name '*.svg' | wc -l)
pngs=$(find "$png" -name '*.png' ! -name '.*' | wc -l)
echo "wrote $pngs thumbnails from $svgs svgs to $png"
if [ "$pngs" -ne "$svgs" ]; then
	echo "avsum_paired_rbz_website.bash: expected $svgs pngs, found $pngs" >&2
	exit 1
fi

python3 py/avsum_paired_rbz_website.py html
