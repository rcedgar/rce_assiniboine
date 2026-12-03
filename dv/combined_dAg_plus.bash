#!/bin/bash -e

cat \
	round1_rods_and_controls.faa \
	dAg_hmmsearch_v1_virioid-like_circles.E1e-6.faa \
	> combined_dAg_plus.faa
