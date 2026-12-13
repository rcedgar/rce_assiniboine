# Flatness: how flat a circle's fold is, and what it is good for

Flatness is the measure this repo previously called "rodness" in
py/rbz_window_rod_geometry.py. The old name is overloaded: "rod" already names
the ROD contig set, the rod-like structural class, and the rod_ends function.
This file documents the measure under the new name and records exactly where it
beats pct_bulge and where it does not.

The short version. Neither feature is good alone; the useful object is the
combined, length-binned score that vleness reports. Flatness is non-monotonic:
the near-perfect rods below 0.002 rarely carry a ribozyme at 400 to 900 nt.
On one circle per ROD family that dip is decisive, 14 of 2,540 (0.6%)
against 49.6% in the next band. Because of it, flatness used as a threshold
never reaches 30% precision there, while pct_bulge reaches 34% recall at that
precision. The response also changes with length, so one table cannot serve
every length. See "Refit on one circle per family, by length" below, which
supersedes the 400 to 900 nt results that follow it in this file.

Most of the ROD-data numbers below come from an earlier sample. It drew
members of clusters with at least 8 members, which over-weights large
families. Its claims that flatness roughly doubles pct_bulge's recall, and that
pct_bulge has a positive low lobe, do not survive the move to one circle per
family.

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

Precision peaks near 0.01. In this sample the collapse below 0.002 rests on
23 circles, two pairs of which are near-duplicate contigs. The one-per-family
refit below confirms it at 400 to 900 nt on 2,540 circles: 0.6% carry a
ribozyme, against 49.6% at 0.002 to 0.005. What those circles are has not been
measured.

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
different operating points cannot be ranked. In this sample flatness roughly
doubled pct_bulge's recall wherever both can operate. That does not hold for
one circle per family, where flatness alone reaches 30% precision at no
threshold; see the refit below.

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

This fit appeared to show that pct_bulge is U-shaped, not monotonic. That
did not hold up; see below.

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

In this fit, pct_bulge below 10 was positive evidence, the middle was
negative, and high bulge was strongly positive. The low lobe was read as the
branched, avsunviroid-like population. One circle per family removes it: below
5% bulge the evidence is negative in every length bin from 400 nt up, -1.67 at
400 to 900 nt. The lobe came from a few large families, not from a branched
population, and this score is no answer to the avsunviroid gap.

This table was fitted on cluster members of 400 to 900 nt at a 3.07% base
rate. It is no longer used. Implementation: py/rbz_flatness_bulge_score.py,
which fits it, cross-validates, and prints it with --emit-table. The bin edges
are explicit rather than quantiles because the informative part of flatness is
its low tail, which quantile bins would bury. The refit below keeps the same
edges.

## Refit on one circle per family, by length

The table above had two problems. It was fitted only on 400 to 900 nt, while
83% of ROD is shorter than 400 nt. Its sample drew members of large clusters,
which over-weights big families. The refit, bash/fit_vleness_by_length.bash,
samples 70% circuclust centroids (dez_rbz_background_null/clusters.tsv, 5.59M
families) uniformly within length bins. It folds nothing new: features come
from big_output/ROD_v1.1_dotbracket.tsv. Labels are significant (!) cmsearch
hits to the answer-key CMs on doubled sequences. Weak (?) hits are excluded;
counting them changes no conclusion (report_any_hit.txt).

| length | centroids | sampled | ribozymes | base rate |
|---|---|---|---|---|
| 100-249 | 2,155,815 | 400,000 | 61 | 0.02% |
| 250-399 | 2,460,194 | 150,000 | 139 | 0.09% |
| 400-900 | 810,153 | 100,000 | 1,402 | 1.40% |
| 901-1500 | 107,463 | 107,463 | 2,544 | 2.37% |
| 1501-3000 | 44,465 | 44,465 | 654 | 1.47% |
| 3001-6000 | 9,572 | 9,572 | 417 | 4.36% |

At 400 to 900 nt the one-per-family base rate is 1.40%, under half the 3.07%
of the earlier sample.

Cross-validated AUC, and recall at precision >= 30%:

| length | flatness alone | pct_bulge alone | old table | per-bin refit |
|---|---|---|---|---|
| 100-249 | 0.452, 0% | 0.384, 0% | 0.545, 0% | 0.525, 0% |
| 250-399 | 0.634, 0% | 0.563, 0% | 0.685, 0% | 0.680, 0% |
| 400-900 | 0.693, 0% | 0.682, 34.4% | 0.773, 41.2% | 0.778, 41.8% |
| 901-1500 | 0.691, 0% | 0.720, 2.3% | 0.740, 0.6% | 0.786, 31.7% |
| 1501-3000 | 0.500, 12.2% | 0.548, 12.8% | 0.607, 12.1% | 0.740, 13.8% |
| 3001-6000 | 0.924, 84.2% | 0.938, 88.0% | 0.848, 76.7% | 0.953, 90.2% |

Four things follow.

- Below 400 nt nothing works. Ribozymes are too rare for any rule to reach
  30% precision, and AUC is near chance.
- At 400 to 900 nt the old table holds up, except at the strict end: at >= 70%
  precision the refit recalls 17.5% against 12.2%.
- Above 900 nt the old table fails and a per-bin table is needed. At 901 to
  1500 nt recall at 30% precision goes from 0.6% to 31.7%. Above 3 kb the old
  table is worse than either feature alone.
- Flatness alone never reaches 30% precision at 400 to 1500 nt. It ranks the
  flattest circles first, and these rarely carry a ribozyme.

The flatness response changes with length. Fraction carrying a ribozyme, by
flatness band (sample counts):

| flatness | 400-900 | 901-1500 | 1501-3000 | >3000 |
|---|---|---|---|---|
| < 0.002 | 14/2,540 (0.6%) | 39/589 (6.6%) | 12/61 (20%) | 1/5 |
| 0.002-0.005 | 190/383 (49.6%) | 146/951 (15.4%) | 11/23 (48%) | 19/20 |
| 0.005-0.01 | 146/272 (53.7%) | 52/284 (18.3%) | 13/20 (65%) | 30/30 |
| 0.01-0.02 | 39/156 (25.0%) | 35/147 (23.8%) | 6/18 (33%) | 34/35 |
| 0.02-0.13 | 281/3,529 (8.0%) | 884/3,045 (29.0%) | 51/257 (20%) | 220/241 (91%) |
| >= 0.13 | 732/93,120 (0.8%) | 1,388/102,447 (1.4%) | 561/44,086 (1.3%) | 113/9,241 (1.2%) |

At 400 to 900 nt the useful band is narrow, 0.002 to 0.01. At 901 to 1500 nt
precision rises with flatness up to 0.13, so longer ribozyme-bearing circles
are less flat. Above 3 kb almost anything below 0.13 carries a ribozyme.

### The score vleness reports

vleness uses five length bins: <400, 400-900, 901-1500, 1501-3000 and >3000 nt.
Each has its own flatness and pct_bulge tables, using the bin edges above. The
<400 table merges the two short sample bins, weighted by pool size. Summing the
two log-likelihood ratios is naive Bayes, and it is overconfident: at a summed
score of 0, the claimed precision was 85% and the observed precision 47%. The
two features are not independent given the class. So each bin also has a
logistic recalibration, fitted on out-of-fold sums:

    S = a_k * (LLR_k(flatness) + LLR_k(pct_bulge)) + b_k

Here b_k carries the bin's prior. S is then the calibrated log-odds that a
circle carries a ribozyme: S = 0 is 50%, S = -2 is 12%. The scales a_k are
0.55 to 0.64, so the sum over-counts by about 60%. Out of fold, weighted to all
5.59M centroids (base rate 0.315%):

| S >= | families kept | ribozymes | precision | recall | precision S implies |
|---|---|---|---|---|---|
| -4 | 76,155 | 7,779 | 10.2% | 44.2% | 10.2% |
| -3 | 24,839 | 6,582 | 26.5% | 37.4% | 26.2% |
| -2 | 14,054 | 5,804 | 41.3% | 33.0% | 40.9% |
| -1 | 8,944 | 4,752 | 53.1% | 27.0% | 53.4% |
| 0 | 4,939 | 3,170 | 64.2% | 18.0% | 69.5% |
| 1 | 2,724 | 1,970 | 72.3% | 11.2% | 80.5% |

The default --minscore is 0: keep a circle when a ribozyme is more likely than
not. A broader screen would use -2. Calibration is close up to S = -1. Above
that, S overstates precision by 5 to 9 points, as at 400 to 900 nt, where
S >= 1 implies 78% and delivers 69%. The error is larger at 1501-3000, where
few circles remain. In the <400 bin S rarely exceeds -4: 563 of 4.6M
families do, weighted, and none of them carries a ribozyme. That is the
honest answer for short circles: no cutoff selects them usefully.

S is calibrated for one circle per 70% family. Members of large ribozyme
families are more likely to carry one than S says, as the 3.07% base rate of
the earlier member sample shows. Relative ranking within a length bin is
unaffected.

### What vleness/vleness.cpp reports

vleness now reports three values for every circle: flatness, pct_bulge and
the calibrated score S. S replaces the earlier published formula
S = (pct_bulge - 12) / 5.21. With TSV or RNAfold input, the output has a
header row and these columns:

| column | meaning | format |
|---|---|---|
| label | input label, cut at the first whitespace for RNAfold input unless --keep-full-label | text |
| length | circle length in nt, which also selects the length bin | integer |
| flatness | circular spread of pair midpoints, 0 for a perfect rod, 1 when nothing pairs | 4 decimals |
| pct_bulge | percent of the circle in unpaired gaps inside composite stems | 1 decimal |
| S | a_k * (LLR_k(flatness) + LLR_k(pct_bulge)) + b_k, calibrated log-odds of carrying a ribozyme | 4 decimals |

In --lsc mode there is no header. Each row holds two structures for one
circle, with columns label, length, flatness1, flatness2, pct_bulge1,
pct_bulge2, S1, S2 and max(S1, S2).

Rows with S below --minscore are dropped; the default is 0. In --lsc mode a
row is kept when max(S1, S2) reaches the cutoff. Use --minscore -1000 to keep
every row. Output that predates this change has the columns label, length,
pct_bulge and the old S, and its S is on a different scale, so old cutoffs
such as 0.75 or 3.0 do not carry over.

The tables are generated into fit_vleness_by_length/vleness_tables.cpp.inc and
vleness_tables.py.inc, and copied into vleness/vleness.cpp and
py/vleness_reference.py. bash/validate_vleness.bash checks the two against
each other exactly. A refit must update both files.

The labels are CM-detectable ribozymes, so the score inherits the answer key's
hammerhead bias. It is a ribozyme score, not a VLE score: on the curated
benchmark, S >= 0 keeps 165 of 507 VLEs and none of 1,100 decoys.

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
| fit_vleness_by_length/report.txt | per-length-bin comparison of single features, old table, pooled and per-bin refits |
| fit_vleness_by_length/final_report.txt | the calibrated vleness score, out of fold, per bin and overall |
| fit_vleness_by_length/vleness_tables.tsv | the five per-length tables with scale and offset |

Scripts: py/rbz_flatness_bulge_score.py for the combined score,
py/rbz_flatness_vs_bulge_rod.py and bash/dez_rbz_flatness_vs_bulge_rod.bash to
build the ROD sample, py/rbz_rodness_vs_bulge_all.py for the AUCs,
py/rbz_family_feature_distributions_all.py for the figure,
py/rbz_rodness_from_folds.py to compute flatness at scale from precomputed
RNAfold output. bash/fit_vleness_by_length.bash and
py/fit_vleness_by_length.py for the length-binned refit and the vleness
tables.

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

One circle per ROD family (70% centroids), 400 to 900 nt, base rate 1.40%,
cross-validated:

| quantity | flatness | pct_bulge | vleness S |
|---|---|---|---|
| AUC | 0.693 | 0.682 | 0.778 |
| recall at 30% precision | 0% | 34.4% | 41.8% |

Earlier member sample, 30,000 circles of 400 to 900 nt, base rate 3.07%:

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
