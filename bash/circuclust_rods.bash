#!/bin/bash -e

cd ../big_output

/bin/time -vo circuclust.id70.time \
	circuclust \
		-cluster ROD_v1.1.len100to6k.sortedbylength.fa \
		-id 0.7 \
		-threads 64 \
		-rotated ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.fa \
		-log circuclust.id70.log
