# Building a background for de novo ribozyme discovery: what has gone wrong

The de novo pipeline scores windows of a circle family and asks whether the
high scorers are ribozymes. Every claim it makes needs negatives: a set of
circle families that resemble dez in everything except carrying ribozymes.
Four constructions have been tried. This records what each one broke, because
the failures turn out to be informative, and the last one appears to be a
limit of the data rather than of the engineering.

## What the background has to match

dez is 129 families of viroid-like circles, 2,000 rods, median 11 rods per
family. A background family has to look like one of those in every property
the score depends on:

| property | dez |
|---|---|
| members per family | 11 |
| circle length | median 548 (q1 477, q3 760) |
| pairwise identity within a family | 0.689 |
| rodness, 0 is a perfect rod | median 0.066 (q1 0.006, q3 0.127) |

Rodness is the one that was missed for a long time, and it is the one that
turns out to matter most.

## Attempt 1: select ROD clusters at 70%

Median pairwise identity 0.972 against dez's 0.689. The structure feature
inverted: median consensus pairs at W=50 was 11.0 against dez's 3.0. A
background whose members are near-identical finds consensus structure
everywhere, so it is harder to beat than dez for a reason that has nothing to
do with ribozymes.

## Attempt 2: pool ROD 70% centroids into new families

Failed outright. Clustering at 70% guarantees centroids are BELOW 70%
identical to each other, not above 60%, so there is nothing to group: median
neighbour count was 0 once self-hits are discounted, and only 460 of 60,001
centroids had the 7 neighbours needed to seed a family.

## Attempt 3: dereplicate large clusters (the current background)

Dereplicating at 85% strips the near-duplicate stack and leaves the divergent
members. Identity falls to 0.757, within 0.068 of dez. 258 families, 3,889
rods, contamination 1 family of 258. This is the background in use.

It has two limits, and both block the questions now being asked.

**It resolves no false-positive rate below 1/257 = 0.0039.** Precision at a
realistic prior turns on the FP rate well below that, so the tail of the score
distribution, which is the only part a screen uses, cannot be measured.

**Its circles are not rods.** Median rodness 0.248 against dez's 0.066, with
1 of 258 families inside dez's interquartile range. Any feature that uses rod
geometry is therefore untestable against it: for a poor rod the partner map is
near random, so a paired rule suppresses the background for a reason unrelated
to ribozymes. Measured directly, that artifact was large enough to make a
family-level AUC appear to rise from 0.784 to 0.825 when the true within-dez
effect was negative.

## Attempt 4: screen the ROD set for rod-like clusters

A rodness screen over 49,238 ROD clusters of size >= 16 found 8.4% at or below
dez's q3 of 0.13, about 4,100 clusters. The yield is real rather than noise in
a 4-sequence median: re-measuring 109 of them with 12 sequences moved the
estimate from 0.091 to 0.096, and typical-rodness controls held at 0.206
exactly.

Supply then collapsed at the next two filters.

A family needs about 8 surviving members after dereplication, and that is
strongly size-dependent: 9.3% of clusters of size 16-31 leave 8 survivors
against 32.5% at size 128+. Dereplicating less aggressively buys supply at a
cost in identity:

```
families with >= 8 survivors, by dereplication level and rodness cut
  derep  keep rate   <=0.10   <=0.13   <=0.16   <=0.20
  nr85       0.068       84      239      687    2,168
  nr90       0.095      140      372    1,043    3,257
  nr95       0.130      220      558    1,529    4,596
```

At dez's rodness threshold, nr85 gives 239 families, fewer than the 258
already in use.

Adding the length match collapses it further. Rod-like clusters are short:
the 830 families at rodness <= 0.13 have median length 292 against dez's 548,
and only 34 fall in a dez-like band of 400 to 900. Requiring rodness <= 0.13
AND dez-like length AND 6 surviving members leaves 23 to 34 families.

## Why attempt 4 cannot be fixed: rod-likeness predicts ribozymes

Of those 34 length-and-rodness matched families, 10 contain a known ribozyme.
Measured properly over 6,129 families, the gradient is monotonic:

| rodness | families | with a ribozyme | rate |
|---|---|---|---|
| 0.00-0.10 | 337 | 27 | 8.0% |
| 0.10-0.13 | 488 | 19 | 3.9% |
| 0.13-0.16 | 1,334 | 34 | 2.5% |
| 0.16-0.21 | 3,970 | 34 | 0.9% |
| current background, about 0.248 | 258 | 1 | 0.39% |

A circle that folds as a good rod is about twenty times more likely to carry a
detectable ribozyme than one that does not. So the negatives thin out exactly
as the match improves, and a large ribozyme-FREE background matched to dez on
rodness does not exist. This is a property of the data, not a shortfall of the
selection.

Two things follow, and both are useful.

**Rodness is a strong standalone predictor that the pipeline does not use.**
It is one cheap whole-circle geometric property, needing no covariance model,
no alignment and no window scan, and it gives a 20x enrichment. Everything
built so far operates on windows inside a family; this operates on the choice
of which families to look at, so the two should multiply rather than compete.

**There is now an external positive set.** 114 ribozyme-bearing families were
found by geometry alone, with no covariance model used in the selection. The
project has had exactly one such family until now, which is why the 18
background ribozyme windows that score below the negatives could never be
followed up.

## What this means for the design

The background is a mixture and always was. Labelling every family by whether
a CM finds a ribozyme in it, and pooling the positives whatever their source,
is the right response and is already what the pipeline does.

The remaining choice is which mismatch to accept, since rodness and length
cannot both be matched at useful scale:

- accept the length mismatch, 292 against 548, and normalise windows per
  family, since a shorter circle yields fewer windows and so a lower
  family-level maximum, which biases in the anti-conservative direction
- accept rodness about 0.18 at matched length, still far better than 0.248
- stratify by length and take the best rodness available within each stratum,
  which matches the length distribution exactly and makes the rodness gap as
  small as supply allows, at the cost of a gap that varies by stratum

The third is being tried next. Whatever is chosen, the rodness of the final
families must be measured AFTER dereplication rather than taken from the
screen: the current background was depleted to 0.4% dez-like where random ROD
clusters are 6 to 7%, and the step responsible has never been identified.
