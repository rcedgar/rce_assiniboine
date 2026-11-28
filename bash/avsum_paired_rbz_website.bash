#!/bin/bash -e
# Circular naview site for sequences with a ribozyme on both strands.
# Each sequence page shows the Naview graph beside a Jupiter plot.

cd "$(dirname "$0")/.."
set -o pipefail

draw=big_avsum_thumbs/website/draw.tsv
svg=big_avsum_thumbs/website/svg
naview=build-linux/rce_naview

bash bash/build_rce_naview.bash

python3 py/avsum_paired_rbz_website.py prepare

if [ ! -f "$draw" ]; then
	echo "avsum_paired_rbz_website.bash: missing $draw" >&2
	exit 1
fi

mkdir -p "$svg"

"$naview" \
	--circular \
	--naview-only \
	--colors black \
	--threads 32 \
	--out-dir "$svg" \
	"$draw"

python3 py/avsum_paired_rbz_website.py jupiter

python3 py/avsum_paired_rbz_website.py html
