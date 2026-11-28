#!/bin/bash -e
# 280x140 thumbnails of the already filtered avsun and decoy sets.
# Reads big_avsum_thumbs/misc/*.tsv and does not modify that directory.

cd "$(dirname "$0")/.."
set -o pipefail

bash bash/build_rce_naview.bash

src_avsun=big_avsum_thumbs/misc/avsun.tsv
src_decoy=big_avsum_thumbs/misc/decoy.tsv
out=big_avsum_thumbs_280

if [ ! -f "$src_avsun" ] || [ ! -f "$src_decoy" ]; then
	echo "avsun_thumbnails_280.bash: missing filtered tsvs under big_avsum_thumbs/misc" >&2
	exit 1
fi

rm -rf "$out/decoy_thumbnails" "$out/misc/decoy_parts"
mkdir -p "$out/avsun_thumbnails" "$out/decoy_thumbnails" "$out/misc/decoy_parts"

nav=build-linux/rce_naview
avsun_lines=$(wc -l < "$src_avsun")
avsun_png_now=$(find "$out/avsun_thumbnails" -name '*.png' ! -name '.*' | wc -l)
if [ "$avsun_png_now" -eq "$avsun_lines" ]; then
	echo "avsun thumbnails already complete ($avsun_png_now)"
else
	rm -rf "$out/avsun_thumbnails"
	mkdir -p "$out/avsun_thumbnails"
	echo "drawing avsun"
	"$nav" --circular --png 280,140 --threads 32 \
		--out-dir "$out/avsun_thumbnails" "$src_avsun"
fi

split -d -a 3 -l 4000 --additional-suffix=.tsv \
	"$src_decoy" "$out/misc/decoy_parts/part_"

for part in "$out/misc/decoy_parts"/part_*.tsv; do
	echo "drawing $part"
	"$nav" --circular --png 280,140 --threads 32 \
		--out-dir "$out/decoy_thumbnails" "$part"
done

decoy_lines=$(wc -l < "$src_decoy")
avsun_png=$(find "$out/avsun_thumbnails" -name '*.png' ! -name '.*' | wc -l)
decoy_png=$(find "$out/decoy_thumbnails" -name '*.png' ! -name '.*' | wc -l)

echo "wrote $avsun_png avsun and $decoy_png decoy thumbnails"
if [ "$avsun_png" -ne "$avsun_lines" ] || [ "$decoy_png" -ne "$decoy_lines" ]; then
	echo "avsun_thumbnails_280.bash: expected $avsun_lines and $decoy_lines pngs, found $avsun_png and $decoy_png" >&2
	exit 1
fi
