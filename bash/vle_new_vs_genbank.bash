#!/bin/bash -e
set -o pipefail
# Find VLE sequences not in GenBank at 90% identity.
# Input FASTAs + families: ../vle_notgenbank_rce/notgenbank_fasta_files.tsv
# Known: ../vle_genbank_rce/big_gb_records/all_Nucleotide.fna, all_Protein.faa
# Output in ../vle_notgenbank_rce/new_vs_genbank:
#   by_input/STUDY.NAME.new.fna/faa   not matched, per input FASTA
#   FAMILY_new.fna/faa                combined per family, labels FAMILY_xxx
#   FAMILY_new.pctid90.fna/faa        centroids at 90% id
#   counts_by_input.tsv, counts_by_family.tsv
# Run from bash/.

indir=../vle_notgenbank_rce
tsv=$indir/notgenbank_fasta_files.tsv
known=../vle_genbank_rce/big_gb_records
out=$indir/new_vs_genbank

nseqs() { grep -c '>' "$1" || true; }

mkdir -p $out/by_input
rm -f $out/*_new.f?a $out/*_new.pctid90.f?a $out/by_input/*.new.f?a

# tsv has CRLF line endings and a header line
tail -n +2 $tsv | tr -d '\r' > $out/inputs.tmp

printf 'FASTA\tFamily\tNrSeqs\tNrNew\n' | tee $out/counts_by_input.tsv
while IFS=$'\t' read -r fa family
do
	ext=${fa##*.}
	case $ext in
		# usearch requires -strand for nt; contig strand is arbitrary
		fna) db=$known/all_Nucleotide.fna; strand="-strand both" ;;
		faa) db=$known/all_Protein.faa; strand="" ;;
		*) echo "Bad extension $fa" >&2; exit 1 ;;
	esac
	name=$(echo "${fa%.*}" | tr -s / .)
	new=$out/by_input/$name.new.$ext

	usearch -usearch_global $indir/$fa -db $db -id 0.9 $strand \
		-notmatched $new > $out/by_input/$name.$ext.log 2>&1 < /dev/null

	# Label = FAMILY_ + first word of defline (prefix not repeated if already there)
	awk -v p="${family}_" '
		/^>/ { sub(/[ \t\r].*/, ""); s = substr($0, 2)
			if (index(s, p) != 1) s = p s
			print ">" s; next }
		{ print }' $new >> $out/${family}_new.$ext
	printf '%s\t%s\t%d\t%d\n' $fa $family $(nseqs $indir/$fa) $(nseqs $new) \
		| tee -a $out/counts_by_input.tsv
done < $out/inputs.tmp
rm -f $out/inputs.tmp

printf 'File\tNrNew\tNrCentroids\n' | tee $out/counts_by_family.tsv
for f in $out/*_new.f?a
do
	ext=${f##*.}
	cent=${f%.*}.pctid90.$ext
	if [ -s $f ] ; then
		usearch -cluster_fast $f -id 0.9 -centroids $cent \
			> $out/by_input/$(basename $f).cluster.log 2>&1
	else
		: > $cent
	fi
	printf '%s\t%d\t%d\n' $(basename $f) $(nseqs $f) $(nseqs $cent) \
		| tee -a $out/counts_by_family.tsv
done
