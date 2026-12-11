#!/bin/bash -e

circuclust \
	-search Deltavirus.fna \
	-db Deltavirus.fna \
	-id 0.5 \
	-maxaccepts 32 \
	-maxrejects 128 \
	-tsvout Deltavirus.circuclust_self_pctid50.tsv
