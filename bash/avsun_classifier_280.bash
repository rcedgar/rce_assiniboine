#!/bin/bash -e

cd "$(dirname "$0")/.."
mkdir -p build-linux big_avsun_classifier_280
g++ -O3 -std=c++17 -Wall -Wextra -pthread \
	-o build-linux/avsun_classifier \
	avsun_classifier/avsun_classifier.cpp \
	image_ascii/image_ascii.cpp
./build-linux/avsun_classifier \
	--px-scale 1.4 \
	--avsun big_avsum_thumbs_280/avsun_thumbnails \
	--decoy big_avsum_thumbs_280/decoy_thumbnails \
	--out big_avsun_classifier_280
