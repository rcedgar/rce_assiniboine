#!/bin/bash -e

cd ../ambi

falabels ambivirus.reorf.rce_edit.fa \
	> all_orf.labels

sort all_orf.labels AmRdRp_chong_orf.labels \
	| uniq -u \
	> orf_b.labels

/mnt/c/src/mega/build-linux-native/muscle-aa \
	-align orf_b.fa \
	-output orf_b.muscle.afa

/mnt/c/src/mega/build-linux-native/muscle-aa \
	-strip_gappy_cols orf_b.muscle.afa \
	-output orf_b.muscle.strip_gappy_cols.afa
