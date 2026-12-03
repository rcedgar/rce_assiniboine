#!/bin/bash -e

cd ../dv

hmmbuild \
	-n rce_dAg \
	rce_dAg.hmm \
	rce_good_orfs.muscle.afa
