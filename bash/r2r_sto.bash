#!/bin/bash -e
# Draw R2R consensus secondary-structure figures (SVG + PDF) for Stockholm files.
# Handles interleaved Stockholm, a missing trailing //, and WUSS pseudoknot
# letters (Aa, Bb, ...), which R2R does not read natively.
# Usage (from bash/): ./r2r_sto.bash [file.sto ...]   default: ../psuedoknots/sto/*.sto
# Output: ../psuedoknots/r2r/NAME.{svg,pdf} plus intermediate NAME.*.sto

outdir=../psuedoknots/r2r
mkdir -p $outdir

files="$@"
if [ -z "$files" ] ; then
	files=$(ls ../psuedoknots/sto/*.sto)
fi

for sto in $files ; do
	name=$(basename $sto .sto)
	echo "=== $name"
	o=$outdir/$name

	# 1. Ensure terminating //, then convert to single-block (pfam) Stockholm,
	#    which R2R requires.
	if tail -n 5 $sto | grep -q '^//' ; then
		cp $sto $o.fixed.sto
	else
		{ cat $sto ; printf '\n//\n' ; } > $o.fixed.sto
	fi
	esl-reformat pfam $o.fixed.sto > $o.pfam.sto

	# 2. Move pseudoknot letter pairs to #=GC SS_cons_N lines.
	python3 ../py/sto_pk_for_r2r.py $o.pfam.sto $o.pk.sto

	# 3. Consensus + covariation annotation (standard Rfam/R2R thresholds).
	r2r --GSC-weighted-consensus $o.pk.sto $o.cons.sto \
		3 0.97 0.9 0.75 4 0.97 0.9 0.75 0.5 0.1

	# 4. Pseudoknot helices: draw as outlines, don't use them for layout.
	sed -i 's|^#=GC SS_cons_\([0-9]*\) .*|&\n#=GF R2R ignore_ss_except_for_pairs _\1 outline|' $o.cons.sto

	# 5. Draw.
	r2r --disable-usage-warning $o.cons.sto $o.svg
	r2r --disable-usage-warning $o.cons.sto $o.pdf
done
ls -l $outdir/*.svg $outdir/*.pdf
