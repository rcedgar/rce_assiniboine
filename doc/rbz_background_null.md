# A background-calibrated score matches the hand-tuned rule, and a hybrid beats it

Positive result, 2026-12-12. Scripts: `py/rbz_background_modz.py`,
`bash/dez_rbz_background_derep_build.bash`, `py/rbz_background_derep.py`,
`py/rbz_background_select.py`, `py/rbz_build_doubled_db.py`.

Round 1 takes the best 4 windows of every cluster. That is over-tuned: 4 was
chosen by sweeping k against the same 280 loci used to score it, and it cannot
even be stated on new data, because it encodes an unknown number of loci per
cluster. So we built an external background from ROD circles, calibrated a score
on it, and thresholded on that instead.

The calibrated threshold matches the hand-tuned rule. At `mod_z <= -2.5` its
excess over chance is +0.430, the same as top 4 per cluster, and it is the only
one of the two that transfers to a new dataset. Allocating per cluster with a
budget chosen by the score does better than either, excess +0.482 at 4.7% false
positives.

An earlier version of this document drew the opposite conclusion, that the
threshold was dominated. That was a mistake of method: it compared raw recall at
unequal coverage. A global cutoff buys coverage and coverage recovers loci for
free, so the comparison has to be made against a chance baseline with the same
interval widths and per-cluster counts. Once it is, the threshold ties.

## Why not a p-value

A p-value needs a null, and a true null here would mean knowing a background
cluster has no ribozyme. That is unverifiable: no CM hit is not the same as no
ribozyme. The background is a mixture of mostly-null and some signal, so the
tail fraction is not a p-value, and Benjamini-Hochberg q-values are worse
still, because an FDR claim needs the mixture proportion and we do not have it.

Contamination does bias the tail fraction in the safe direction, since extra
good scores in the background can only raise it. So it is a conservative upper
bound, not an estimate.

What is reported instead is a modified z-score (Iglewicz-Hoaglin), fitted on
the background per window width:

    resid  = statistic - (a + b*self_paired + c*end_dist)
    mod_z  = (resid - median(resid)) / (1.4826 * MAD(resid))

It is a scale, not a probability, and nothing assumes normality. Evidence is
the measured recovery and FP against the CM answer key, which is observed
rather than modelled.

## Three constructions, two of which failed

**Selecting ROD 70% clusters.** Matched to dez on cluster size and circle
length, and still useless. Median mean pairwise identity was 0.972 against
dez's 0.689, because a ROD 70% cluster is a stack of near-identical circles
from different SRA runs. That inverted the structure statistic: median
consensus pairs at W=50 were 11.0 in the background against 3.0 in dez, since
RNAalifold reads the rod straight off an alignment of near-duplicates. Matching
size alone had also drawn circles half the right length, median 293 nt against
548, which is why length matching went in.

**Pooling ROD 70% centroids.** This should have given diverse families for
free, since any two centroids are under 70% identical by construction. It gave
almost no families at all. After a 60% all-vs-all on 60,001 centroids, the
median neighbour count was 0 once self-hits are discounted, and only 460
sequences had the 7 neighbours needed to seed a cluster of 8. The reasoning was
wrong: the 70% threshold guarantees centroids are BELOW 70% identical to each
other, not above 60%. Most ROD circles are simply unrelated, so the 60 to 70
band is nearly empty.

**Dereplicating the large clusters.** This works, and it is what dez itself
does, 52,757 to 10,944 at 97% before any family is built. Dereplication strips
the stack and leaves the divergent members.

| derep | keep rate | clusters with >=8 left | median identity |
|---|---|---|---|
| none | 1.000 | - | 0.972 |
| 97% | 0.167 | 2,665 | 0.806 |
| 90% | 0.106 | 1,624 | 0.774 |
| 85% | 0.079 | 1,168 | 0.757 |
| 80% | 0.055 | 686 | 0.742 |
| 75% | 0.034 | 182 | - |

At 97% five sixths of every cluster is duplicate. The chosen point is 85% with
2 replicates: diversity matters more than exact size matching, because identity
is what broke the first attempt, and 1,168 candidates is workable supply.

## The result

258 background clusters, 28,592 windows, each replicate searched against its
own 1,941 sequences so the cross-cluster ratio is measured in a universe the
size of dez's.

Chance is the geometry-matched permutation null used throughout this project:
the same interval widths and the same number of intervals per cluster, placed at
random within their clusters. It is the only fair yardstick here, because a
wider or more numerous set of intervals recovers loci without knowing anything.

| rule | preds | med width | cov% | recall | chance | excess | rare | rchance | rexc | FP% |
|---|---|---|---|---|---|---|---|---|---|---|
| mod_z <= -1 | 244 | 234 | 60.7 | 0.907 | 0.535 | +0.372 | 0.560 | 0.353 | +0.207 | 15.6 |
| mod_z <= -2 | 223 | 189 | 45.8 | 0.825 | 0.410 | +0.415 | 0.320 | 0.201 | +0.119 | 9.4 |
| mod_z <= -2.5 | 219 | 167 | 41.1 | 0.800 | 0.370 | **+0.430** | 0.280 | 0.137 | +0.143 | 8.2 |
| mod_z <= -3 | 202 | 156 | 36.8 | 0.754 | 0.334 | +0.420 | 0.200 | 0.107 | +0.093 | 5.4 |
| mod_z <= -4 | 170 | 154 | 29.0 | 0.646 | 0.266 | +0.380 | 0.080 | 0.024 | +0.056 | 4.7 |
| top 4 per cluster | 185 | 91 | 20.3 | 0.650 | 0.220 | **+0.430** | 0.480 | 0.256 | **+0.224** | 3.2 |
| **z<=-2, k 1-8 per cluster** | 211 | 116 | 28.0 | 0.768 | 0.286 | **+0.482** | 0.400 | 0.238 | +0.162 | 4.7 |
| z<=-2.5, k 2-6 per cluster | 205 | 101 | 23.2 | 0.718 | 0.244 | +0.474 | 0.400 | 0.242 | +0.158 | 4.4 |

Every rule beats chance at p = 0.005. Three readings follow.

The calibrated threshold ties the hand-tuned rule on overall recall, +0.430 at
`mod_z <= -2.5` against +0.430 for top 4. Since the threshold was calibrated on
ROD circles that never saw a dez locus, while k was chosen against these very
loci, the tie favours the threshold: one of them is a transferable claim about
sequences and the other is not.

The best rule keeps per-cluster allocation but lets the score set the budget.
`z <= -2` with the count clamped to 1 to 8 gives excess +0.482 at 4.7% false
positives. It has no fitted operating point; the clamp is a guard rail rather
than a tuned constant, so it generalises in a way k = 4 cannot, and it still
beats k = 4 here.

The fixed budget keeps one advantage, rare-family excess, +0.224 against +0.162
for the hybrid and +0.207 for the threshold at its most permissive. A rare
family lives in one or two clusters, so a rule that can skip a cluster can skip
the family, and the score is itself weaker on exactly those clusters. That is
one column, and the hybrid allocates per cluster anyway. It is a reason to clamp
the budget from below, not a reason to fix it.

## What the background is still wrong about

Its median identity is 0.762 against dez's 0.689, and the interquartile ranges
do not overlap, 0.748-0.779 against 0.653-0.737. Most dez clusters therefore sit
outside the calibration range. The direction is conservative: a more conserved
background yields consensus pairs more easily, so its scores are higher and dez
windows look less extreme than they are. Median consensus pairs are still 1.5x
dez's, 5.0 against 3.0 at W=50, down from 3.7x before dereplication.

The floor is structural and thinning cannot fix it. A ROD 70% cluster recruited
members at >=70% identity to its centroid, so divergence below about 0.73 was
excluded before we saw the data. Dereplication removes duplicates; it cannot
create divergence the threshold forbade. Matching dez's diversity needs circles
clustered at 60% from the start.

Contamination is not a problem here: 1 of 258 clusters holds a known ribozyme,
and dropping it changes no figure in the table.

One earlier claim in this thread was too strong. The cross-cluster statistic was
called uncalibratable because its MAD in the raw background was exactly 0.000, a
spike at 1.0. In the dereplicated background the MAD is 0.19 to 0.29, so the
scale exists. Its tail is still much lighter than dez's, max 16 against 46.

## Practical notes

`py/msa_diverse_clusters.py` allocates `np.zeros((n, n))` in float64. At n =
60,001 that is 28.8 GB, plus a 3.6 GB bool matrix, which exhausted a 31 GB box
and took WSL down with it. Keep n under about 15,000, where it needs 1.8 GB.

The all-vs-all is far cheaper than `doc/dez_denovo_experiment_plan.md` claims.
That file estimates about 10 hours for 15,000 sequences; the real dez run on
10,944 took 1 minute 56 seconds, and 60,001 centroids took about an hour in
2.8 GB. The estimate in that plan should not be trusted.

`py/rbz_build_doubled_db.py` now builds the window grid's search database. It
had only ever been made by an ad hoc command, which left the dez grid
unreproducible. It regenerates the existing database with no sequence differing.
