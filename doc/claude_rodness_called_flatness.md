# Flatness: how flat a circle's fold is, and what it is good for

Flatness is the measure this repo previously called "rodness" in
py/rbz_window_rod_geometry.py. The old name is overloaded: "rod" already names
the ROD contig set, the rod-like structural class, and the rod_ends function.
This file documents the measure under the new name and records exactly where it
beats pct_bulge and where it does not.

The short version. Flatness is the better single feature on real ROD data by
AUC, 0.719 against 0.619, and at moderate selectivity. It is NOT better in the
high-precision tail, where pct_bulge wins, and it is non-monotonic: precision
peaks near flatness 0.01 and appears to fall below 0.002, though that dip rests
on 23 circles and should be treated as provisional. At the operating points a screen
would use, flatness is about twice as good: at 50% precision it recalls 37.9%
of ribozyme-bearing circles where pct_bulge recalls 18.5%. Combining the two
adds nothing there. pct_bulge only reaches precision above about 60%, which
flatness cannot attain at any threshold.

An earlier draft of this file claimed the opposite about the tail, on the
strength of the curated VLE benchmark. That benchmark is misleading here: its
decoys are 2 to 5 kb viruses containing almost no rods, so flatness's extreme
tail looked pure. Real ROD contains many excellent rods with no ribozyme, which
is the whole reason a rodness-matched background could not be built.

## How it is calculated

A viroid-like circle folds as a long imperfect duplex, so position i pairs with
C - i for a constant C, and every base pair therefore shares the same midpoint
(i + j)/2. Flatness is the spread of those midpoints. A perfect rod has one
midpoint and zero spread.

Given a dot-bracket string for a circle of length L:

1. Build the pair table. For each pair (i, j) with j > i, take the midpoint
   m = ((i + j) / 2) mod (L / 2).
   The modulus is L/2, not L, because a midpoint is ambiguous by half a
   circumference: C/2 and C/2 + L/2 are the two ends of the same rod.
2. Treat each m as an angle on a circle of circumference L/2,
   a = 2*pi*m / (L/2), and take the mean resultant length
   R = sqrt(mean(cos a)^2 + mean(sin a)^2).
3. flatness = sqrt(-2 * ln R) / (2*pi), the circular standard deviation,
   normalised so a uniform scatter of midpoints approaches 1.

R is floored at 1e-12, which caps flatness near 0.84 rather than letting it
diverge, so the measure saturates for genuinely unstructured sequences.

The implementation is rod_ends() in py/rbz_window_rod_geometry.py, which returns
the two rod ends, the equator separation and the flatness together. The ends
come from a single pair, the one of greatest circular separation, while flatness
comes from all of them, so the end positions are much noisier than the flatness
value: one spurious long-range pair relocates both ends while barely moving
flatness.

## Properties and limits

Rotation invariant. A constant shift moves every midpoint equally, so flatness
does not depend on where the circle was linearised. Measured directly, folding
with RNAfold -circ instead of linearly moves the median on 400 dez rods from
0.053 to 0.051.

Unweighted over pairs. A circle with one long clean duplex plus many short local
hairpins is scored by pair count, not pair span, so local noise can outvote the
rod.

Blind to antipodal symmetry. Because the modulus is L/2, a structure whose
midpoints cluster at two values half a circumference apart scores as flat.

Cheap. One fold, then a linear pass over the pair table. No alignment, no
covariance model, no homology search.

## On real ROD data, which is the case that matters

A uniform random sample of 30,000 ROD circles of 400 to 900 nt, both features
computed from the same precomputed dot-bracket, labelled by cmsearch with the
answer-key CMs. Base rate 3.07%. The sample is uniform rather than stratified
on purpose: dez_rbz_background_null/rodctrl.fa was drawn stratified by flatness
band and would inflate flatness's apparent separation.

| decoy FPR | flatness recall | pct_bulge recall | flatness precision | pct_bulge precision |
|---|---|---|---|---|
| 5% | 49.9% | 38.2% | 24.0% | 19.4% |
| 1% | 35.1% | 21.0% | 52.5% | 39.9% |
| 0.2% | 4.3% | 12.6% | 40.8% | 66.7% |
| 0.05% | 0.5% | 6.4% | 23.8% | 80.8% |

AUC is flatness 0.719, pct_bulge 0.619. Flatness leads down to about 1% FP
rate and loses below it.

Flatness is non-monotonic, which is the substantive finding:

| flatness cut | ribozyme | not | precision |
|---|---|---|---|
| <= 0.020 | 247 | 156 | 61.3% |
| <= 0.010 | 234 | 138 | 62.9% |
| <= 0.005 | 149 | 112 | 57.1% |
| <= 0.002 | 7 | 25 | 21.9% |

Precision peaks near 0.01. The apparent collapse below 0.002 rests on 23
circles, two pairs of which are near-duplicate contigs, so treat it as
provisional rather than as a finding.

An earlier version of this file explained that collapse by saying the flattest
circles are tandem repeats or other low-complexity sequence. That was asserted,
not measured, and it is wrong. Measured on the same sample, the flattest band
has a 10-mer repeat fraction of 0.000 and dinucleotide entropy 3.92, the
highest of any band, against 0.009 and 3.82 for circles at flatness 0.25 to
0.35. Low complexity is MORE common at high flatness, not less. Of the 23
circles below 0.002 exactly one looks artifactual, at pct_bulge 0.2 and
pct_paired 97.4.

Filtering on pct_paired does not change the picture, because there is nothing
artifactual to remove: a cut at 80 drops 23 of 30,000 circles and leaves the
dip in place, and a cut at 70 drops 13% of the data including 358 ribozymes.
If obvious artifacts are to be filtered, that belongs in preprocessing, and on
this evidence it would not alter the flatness response.

What does hold, and is what the combined score exploits, is that flatness is
informative band-wise rather than as a cumulative threshold: the 0.005 to 0.01
band reaches 77.9% precision on 122 circles, while a threshold at <= 0.01 gets
only 62.9% because it also sweeps in everything below. pct_bulge measures the
duplex imperfection that flatness is blind to, which is why the two carry
different information despite a correlation of only -0.25.

The honest summary is recall at a FIXED precision, since rules compared at
different operating points cannot be ranked. Flatness roughly doubles
pct_bulge's recall wherever both can operate:

| precision target | flatness | pct_bulge | both thresholds, cross-validated |
|---|---|---|---|
| >= 30% | 47.8% | 30.2% | 47.0% |
| >= 50% | 37.9% | 18.5% | 37.6% |
| >= 70% | unreachable | 10.5% | 18.1% at 62% precision |

The thresholds at 50% precision are flatness <= 0.088 and pct_bulge >= 24.5.

Two things follow. At the operating points a screen would actually use,
flatness is the better feature by about a factor of two in recall, and the
both-threshold rule adds nothing: 37.6% against 37.9%. Only above about 60%
precision does pct_bulge contribute something flatness cannot reach at any
threshold, which is where the non-monotonic tail bites.

"Both thresholds" here means a circle is kept only if flatness <= a AND
pct_bulge >= b, with a and b chosen together.

The both-threshold figures are 2-fold cross-validated because searching over
two thresholds at once overfits. An in-sample search returned 71.0% precision
for flatness <= 0.02 AND pct_bulge >= 25; held out, the same procedure delivers
62.1%. Treat any single quoted threshold pair here as optimistic.

Adding the two features instead of requiring both does not help. Scoring each
circle by w*pct_bulge_z + (1-w)*(-flatness_z) and sweeping w, the best weight
is 0, which is flatness on its own. A sum lets a very flat circle make up for
having few bulges; requiring both thresholds refuses that trade, which is why
the two rules behave differently.

## A single score, for one threshold downstream

Setting two thresholds in post-processing is awkward, and a weighted sum of the
two features does not work: the best weight is 0, which is flatness alone.
Scoring in log-odds does work, and fixes both of the reasons the sum failed.

    score = LLR(flatness) + LLR(pct_bulge)

Each term is an empirical log-likelihood ratio read from a binned table,
log(P(bin | ribozyme) / P(bin | not)). Twenty numbers in total, one addition at
runtime, one threshold afterwards.

Why this and not a sum of the features. Adding log-odds multiplies odds, which
is the soft form of requiring both features to be favourable: a strongly
negative term cannot be bought off by a strongly positive one, as it can in a
linear sum. Binning assumes nothing about monotonicity, so flatness's dip below
0.002 is read off the data rather than fought. And a likelihood ratio carries no
prior, so it transfers to a population with a different base rate; add
log(prior odds) for calibrated probabilities.

Recall at fixed precision, 5-fold cross-validated:

| rule | prec >= 30% | prec >= 50% | prec >= 70% |
|---|---|---|---|
| flatness alone | 47.8% | 37.9% | 0.0% |
| pct_bulge alone | 30.2% | 18.5% | 10.5% |
| sum of log-odds | 45.0% | 39.2% | 19.5% |

The gain is at the strict end. Flatness alone cannot reach 70% precision at any
threshold; the combined score does. Out-of-fold operating points, base rate
3.07%, score range -1.72 to 9.31:

| score >= | kept | TP | recall | precision | enrichment |
|---|---|---|---|---|---|
| 7.0 | 129 | 103 | 11.2% | 79.8% | 26x |
| 6.0 | 252 | 178 | 19.3% | 70.6% | 23x |
| 5.0 | 354 | 230 | 25.0% | 65.0% | 21x |
| 4.0 | 469 | 288 | 31.3% | 61.4% | 20x |
| 3.0 | 661 | 353 | 38.4% | 53.4% | 17x |
| 2.0 | 833 | 361 | 39.2% | 43.3% | 14x |

Threshold 3.0 is a reasonable default: 53% precision at 38% recall, matching
flatness alone at its best while remaining a single number.

Fitting it also turned up something the per-feature analysis had missed.
pct_bulge is U-shaped, not monotonic:

    flatness                      pct_bulge
    [0.000, 0.002)  +2.290        [  0,   5)  +0.707
    [0.002, 0.005)  +3.798        [  5,   8)  +0.746
    [0.005, 0.010)  +4.675        [  8,  10)  +0.384
    [0.010, 0.020)  +3.207        [ 10,  12)  -0.426
    [0.020, 0.040)  +3.144        [ 12,  15)  -0.779
    [0.040, 0.080)  +2.777        [ 15,  18)  -0.985
    [0.080, 0.130)  +1.694        [ 18,  21)  +0.234
    [0.130, 0.200)  -0.520        [ 21,  24)  +1.735
    [0.200, 0.300)  -0.680        [ 24,  27)  +2.658
    [0.300, 1.010)  -0.515        [ 27, 101)  +4.487

Low bulge below 10 is positive evidence, the middle is negative, and high bulge
is strongly positive. The low lobe is very likely the branched population:
avsunviroids sit at median pct_bulge 7.4 against the decoys' 10.7. So this
score reaches both the rod-like VLEs and some of the branched ones that any
monotonic use of pct_bulge discards, which is a partial answer to the
avsunviroid gap described above. It has not been confirmed on labelled
avsunviroids in ROD.

The table is fitted on ROD circles of 400 to 900 nt at a 3.07% base rate and
should be refitted outside that. The sample contains near-duplicate contigs, so
effective sample size is smaller than the counts suggest and the thinner bins,
flatness below 0.005 in particular, are correspondingly uncertain. It is fitted against CM-detectable ribozymes,
so it inherits the answer key's hammerhead bias.

Implementation: py/rbz_flatness_bulge_score.py, which fits the table,
cross-validates, and prints it with --emit-table. The bin edges are explicit
rather than quantiles because the informative part of flatness is its low tail:
circles below 0.002 are 0.1% of the data and quantile bins would bury them.

The score is built into vleness (vleness/vleness.cpp), which replaces the
earlier one-term S = (pct_bulge - 12) / 5.21. It writes label, length,
flatness, pct_bulge and S, where S is the sum of log-odds above with the table
hard-coded. The default --minscore is 3.0. In --lsc mode it writes flatness1,
flatness2, pct_bulge1, pct_bulge2, S1, S2 and max(S1, S2). Scoring the 30,000
fitting circles with vleness reproduces flatness exactly and gives, in sample,
674 circles at S >= 3 with 357 ribozymes (53.0% precision, 38.8% recall). The
Python reference is py/vleness_reference.py, and bash/validate_vleness.bash
checks vleness against it. If the table is refitted, update it in both files.

## Where the advantage is real on the curated benchmark

All numbers below come from the 100-per-family benchmark,
big_output/controls_folds_100_per_family.tsv: 6 VLE families and 11 decoy
families, every family n = 100 except zetavirus at 7. Because the families are
equal sized, a pooled AUC is already the equal-weight family mean; the fully
balanced mean over all 5 x 11 family pairs reproduces the pooled value to four
decimals.

By AUC over rod-like VLE families only, the two measures are tied, and
pct_bulge is marginally ahead:

| VLE family | flatness | pct_bulge |
|---|---|---|
| pospiviroid | 0.984 | 0.972 |
| ribozyvirus | 0.973 | 0.972 |
| ambivirus | 0.969 | 0.976 |
| obelisk | 0.944 | 0.963 |
| pooled | 0.967 | 0.971 |

Flatness wins 5 of the 11 decoy families, pct_bulge the other 6. On that
evidence alone there is nothing to choose between them.

The tail is where they separate. Recall of rod-like VLEs at a matched decoy
false-positive rate:

| decoy FPR | flatness | pct_bulge |
|---|---|---|
| 5% | 90.0% | 93.2% |
| 1% | 66.8% | 75.5% |
| 0.2% | 42.2% | 8.0% |

pct_bulge is better at loose thresholds and collapses at tight ones. Per family
at 0.2%, flatness recalls 73% of pospiviroids against 15%, and 73% of
ribozyviruses against 0%. The reason is that a true rod sits at flatness 0.003
to 0.005 while the decoy median is 0.301, so the extreme tail of flatness is
almost pure rod, whereas the high tail of pct_bulge still contains decoys that
happen to carry many bulges.

The second advantage is robustness. Over all VLE families, including the
branched ones, flatness scores AUC 0.927 against pct_bulge's 0.803. That gap is
produced entirely by avsunviroids, where pct_bulge is anti-predictive at AUC
0.129: a branched fold has multiloops where a rod has bulges, so avsunviroids
carry fewer bulges than random circles and pct_bulge ranks them below the
decoys. Flatness merely degrades to chance there, 0.458 after length adjustment.
Degrading to chance is recoverable; inverting is not.

## What flatness does not do

It does not find branched VLEs. At a matched 5% decoy FP rate both measures
recall 3 to 4% of avsunviroids, against 86 to 95% for the other families. No
whole-circle shape feature reaches them, and that is a job for local
conserved-structure scanning rather than for a global prior.

Its margin over pct_bulge shrinks against short decoys. Against humancirc, the
shortest decoy family at a median 280 nt, flatness scores 0.888 and pct_bulge
0.916. humancirc supplies about 60% of all false positives at a 5% cut for both
measures. Much of flatness's apparent strength against the full decoy set comes
from the decoys being 2 to 5 kb viruses, which are trivially not rods.

## Figures and tables

| file | what it shows |
|---|---|
| analyze_circle_features_per_family/family_feature_distributions_all.png | per-family distributions of flatness and the five bulge features, every decoy family separate, filter cuts drawn in |
| analyze_circle_features_per_family/family_feature_stats_all.tsv | the same as numbers: median, median length, dBIC, fraction below each cut |
| analyze_circle_features_per_family/family_feature_distributions.png | the earlier version with decoys pooled, kept for comparison |
| analyze_circle_features_100_per_family/rodness_vs_bulge_all.tsv | per-VLE-family AUC for flatness and pct_bulge, all families |
| analyze_circle_features_100_per_family/rodness_vs_bulge.tsv | the same restricted to the committed, avsunviroid-free feature table |
| analyze_circle_features_100_per_family/feature_ranking.tsv | the original 24-feature ranking, which excluded avsunviroids |
| dez_rbz_background_null/fvb_features.tsv | flatness and pct_bulge for the 30,000-circle ROD sample, the input to the combined score |
| dez_rbz_background_null/fvb.log | how that sample was drawn |

Scripts: py/rbz_flatness_bulge_score.py for the combined score,
py/rbz_flatness_vs_bulge_rod.py and bash/dez_rbz_flatness_vs_bulge_rod.bash to
build the ROD sample, py/rbz_rodness_vs_bulge_all.py for the AUCs,
py/rbz_family_feature_distributions_all.py for the figure,
py/rbz_rodness_from_folds.py to compute flatness at scale from precomputed
RNAfold output.

## Key numbers

| quantity | flatness | pct_bulge |
|---|---|---|
| AUC, all VLE families | 0.927 | 0.803 |
| AUC, rod-like VLE families only | 0.967 | 0.971 |
| AUC, avsunviroid only | 0.766 | 0.129 |
| recall of rod-like VLEs at 5% decoy FPR | 90.0% | 93.2% |
| recall of rod-like VLEs at 0.2% decoy FPR | 42.2% | 8.0% |
| ROD recall at 50% precision | 37.9% | 18.5% |
| ROD recall at 30% precision | 47.8% | 30.2% |
| median, pospiviroid | 0.005 | 23.7 |
| median, decoys | 0.301 | 10.7 |

Real ROD data, 30,000 circles of 400 to 900 nt, base rate 3.07%:

| quantity | flatness | pct_bulge |
|---|---|---|
| AUC | 0.719 | 0.619 |
| recall at 1% FPR | 35.1% | 21.0% |
| recall at 0.05% FPR | 0.5% | 6.4% |
| precision at 0.05% FPR | 23.8% | 80.8% |

On the earlier 41% figure. That was measured on members of clusters holding at
least 11 rod-like sequences, a more selective population than a random draw. A
uniform random sample of the same length band gives 31.7% at flatness <= 0.13,
consistent with the 33.0% from the flatness-band control. Quote 32% for a
random circle and reserve 41% for the clustered selection.
