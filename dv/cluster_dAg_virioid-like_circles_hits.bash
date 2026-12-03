python ../py/tbl2tsv.py dAg_hmmsearch_v1_virioid-like_circles.reorf.tbl 20 \
	> dAg_hmmsearch_v1_virioid-like_circles.reorf.tsv

cut -f1 dAg_hmmsearch_v1_virioid-like_circles.E1e-6.tsv \
	| sort \
	| uniq > dAg_hmmsearch_v1_virioid-like_circles.E1e-6.labels

usearch \
	-cluster_fast dAg_hmmsearch_v1_virioid-like_circles.E1e-6.faa \
	-id 0.9 \
	-centroids dAg_hmmsearch_v1_virioid-like_circles.E1e-6.uclust_pctid90.faa \
	-uc dAg_hmmsearch_v1_virioid-like_circles.E1e-6.uclust_pctid.uc
