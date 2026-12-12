# A background null does not replace per-cluster selection

Negative result, 2026-12-12. Scripts: `py/rbz_background_modz.py`,
`bash/dez_rbz_background_derep_build.bash`, `py/rbz_background_derep.py`,
`py/rbz_background_select.py`, `py/rbz_build_doubled_db.py`.

Round 1 takes the best 4 windows of every cluster. That looks over-tuned, since
4 encodes a property of this dataset, so we built an external background from
ROD circles to calibrate a score and threshold on it instead. The threshold
loses. Taking 4 per cluster beats it at every comparable operating point, and
beats it badly on the rare families. Calibration was never the weak part.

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

| rule | windows | preds | med width | cov% | recall | rare | FP% |
|---|---|---|---|---|---|---|---|
| mod_z <= -1 | 3626 | 245 | 228 | 60.3 | 0.914 | 0.600 | 14.3 |
| mod_z <= -2 | 2337 | 223 | 189 | 45.8 | 0.825 | 0.320 | 9.4 |
| mod_z <= -3 | 1718 | 202 | 156 | 36.8 | 0.754 | 0.200 | 5.4 |
| mod_z <= -4 | 1325 | 170 | 154 | 29.0 | 0.646 | 0.080 | 4.7 |
| **top 4 per cluster** | 516 | 185 | 91 | 20.3 | 0.650 | **0.480** | **3.2** |
| z<=-2, k 1-8 per cluster | 925 | 211 | 116 | 28.0 | **0.768** | 0.400 | 4.7 |
| z<=-2.5, k 2-6 per cluster | 691 | 205 | 101 | 23.2 | 0.718 | 0.400 | 4.4 |

Coverage is the column that makes this readable. A global cutoff at -1 recovers
0.914 of loci only because it covers 60% of all alignment columns in intervals
of median width 228. At 29% coverage it gets 0.646 recall and 0.080 rare, worse
than top 4 at 20.3%.

So the thing that generalises is **allocating a budget per cluster**, not the
threshold. A rare family lives in one or two clusters, and any rule that can
skip a cluster can skip the whole family. A global cutoff spends its budget
wherever scores run high and does exactly that.

A fixed budget also beats a score-driven one on rare families, 0.480 against
0.400, for a pointed reason: the score is itself biased against those clusters,
so letting it choose the budget takes windows from the families we most want.
The adaptive version does buy overall recall, 0.768 against 0.650, if that is
the trade wanted.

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
