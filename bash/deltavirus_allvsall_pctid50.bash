#!/bin/bash -e

# True all-vs-all: accept/reject limits are far above the number of sequences
# (860), so a missing pair means identity < 50%.

cd ../deltavirus

circuclust \
	-search Deltavirus.fna \
	-db Deltavirus.fna \
	-id 0.5 \
	-maxaccepts 100000 \
	-maxrejects 100000 \
	-tsvout Deltavirus.circuclust_allvsall_pctid50.tsv
