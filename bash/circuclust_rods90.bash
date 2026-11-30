#!/bin/bash -e

cd ../big_output

/bin/time -vo circuclust.id90.time \
	circuclust \
		-cluster ROD_v1.1.len100to6k.sortedbylength.fa \
		-id 0.9 \
		-threads 64 \
		-rotated ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd90.fa \
		-log circuclust.id90.log
