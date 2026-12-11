#!/bin/bash -e
# Resolve literature.tsv references to PMID/DOI/PMCID and download
# open-access PDFs (PMC OA S3; optionally Unpaywall).
# Run from bash/. Run genbank_literature.bash first.
#
# Optional: export UNPAYWALL_EMAIL=you@example.org to also try Unpaywall
# for DOIs that are not in the PMC open-access set.

python3 ../py/genbank_literature_fetch.py \
	../big_genbank/literature.tsv \
	../big_genbank
