#!/bin/bash -e

python $py/bin_and_plot_tsv_column.py --input Deltavirus.circuclust_allvsall_pctid50.tsv  --field 4 --plot identity_distribution.png --minx 50 --dx 5 --bins 10 --barw 4 --title "DV identities"
