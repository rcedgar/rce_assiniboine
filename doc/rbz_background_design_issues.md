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

## Attempt 5: select rod-like MEMBERS, not rod-like clusters

The user supplied `big_output/ROD_v1.1_dotbracket.tsv`, an RNAfold dot-bracket
for all 11.3M ROD contigs, folded with -circ. I had said this would not help,
reasoning that the lever was reaching below cluster size 16, where clusters
almost never leave 8 survivors. That was right about that lever and wrong about
the one that mattered: with folds for every contig, rodness becomes a property
of a SEQUENCE rather than of a cluster, and requiring a whole cluster to be
rod-like is what had collapsed supply.

The file validates. All 320 sampled labels are present, lengths agree 320/320,
and rodness computed from its dot-brackets differs from rodness computed from
folds made here by a median of 0.004. Circular folding does not move the
measure either: on 400 dez rods, median rodness is 0.053 folded linearly and
0.051 with -circ, so the sampled screen and these folds are comparable and
nothing already measured needed redoing.

Selecting members rather than clusters recovers the match completely:

| | families | rodness | length | members |
|---|---|---|---|---|
| dez, the target | 129 | 0.066 | 548 | 11 |
| current background | 258 | 0.248 | 546 | 15 |
| cluster-median view | 23-34 | 0.094 | 483 | 6+ |
| member-level view | 720 | 0.056 | 522 | 16 |

720 families where the best honest option had been 34, and rodness slightly
better than dez's rather than worse. Matching on rodness no longer costs
length. The stratify-by-length plan was written for a trade-off that turned
out not to exist, and was dropped.

## Why attempt 5 fails too: the rod-like members are near-duplicates

Members of a ROD 70% cluster all sit at least 70% identical to their centroid,
so eleven members taken as they come reproduce attempt 1. dez's families are
not thresholded, they are farthest-first diverse selections, which is why they
have a median of 11 members, so the background was built the same way, reusing
pick_members from msa_diverse_clusters.

It yields almost nothing. Of 720 clusters, 6 gave 11 diverse members. 367 gave
exactly one, meaning every other rod-like member was above 97% identical to it.
Sweeping the diversity threshold shows there is no setting that buys both count
and divergence:

```
  max_id   families of 11   identity of those 11
    97.0                6                   86.7
    98.0               12                   87.3
    99.0               29                   89.2
    99.5               67                   93.1
   100.0              720                   98.7
```

dez sits at 68.9 and the current background at 76.2, so 720 families costs
98.7, which is attempt 1 exactly. Source cluster size does not rescue it:
clusters of 100+ members still give a median of 2 diverse rod-like members. The
diversity of a large ROD cluster lives in its NON-rod-like members; its
rod-like members are redundant contigs of one element.

So ROD cannot supply a background that is rod-like, dez-length and dez-diverse
at once. Three independent walls, all properties of the data: rod-like circles
carry ribozymes at a high rate, rod-like members within a cluster are
near-duplicates, and distinct clusters sit below 60% identity so they cannot be
merged into one family.

## Rodness predicts ribozymes much more strongly than first measured

The 720 rod-like, dez-length families were searched with the answer-key CMs,
which played no part in selecting them. 320 of 720 hold a known ribozyme, 44.4%,
and 41.4% of the 16,691 individual sequences do.

That is not a member-count artifact. A family counts as positive if any member
hits, so more members means more chances, but the rate is flat: 44.3% examining
one member per family, 44.4% examining sixteen.

It is five times the 8.0% reported earlier for rodness 0.00-0.10. The earlier
figure used cluster-MEDIAN rodness, which admits clusters that merely average
low while holding mixed members; per-sequence rodness selects genuinely
rod-like sequences. The per-sequence measure is the better one.

Holding length at 400-900 and varying only rodness shows the effect is shape,
not size, and that it is close to binary rather than graded:

| rodness | sampled | with a ribozyme |
|---|---|---|
| 0.00-0.13 | 2,000 | 33.0% |
| 0.13-0.20 | 2,000 | 2.2% |
| 0.20-0.30 | 2,000 | 1.6% |
| 0.30-0.50 | 2,000 | 2.4% |

Rod-like is 33%, everything else is about 2% and flat. Against the current
background's 0.39% that is a 100-fold enrichment from one cheap geometric
property, with no covariance model, no alignment and no homology in the
selection. For comparison, the bar set for this project was 90% sensitivity at
75% false positives, which is 25% precision.

Two cautions. It is overwhelmingly hammerhead: 303 of the 320 families hit
hhr_all_270322 and only 11 distinct CMs appear at all, so this finds
hammerhead-bearing viroid-like elements rather than ribozymes broadly. And
400-900 nt is the viroid size range, which the control above holds fixed but
which still bounds what the filter has been shown to do.

## What the rod-like set is actually for

It is not a background. 320 of its families are positives and the 400 with no
CM hit are rod-like, correctly sized, unannotated circles, which is the de novo
candidate set this project exists to produce.

For the positive set, ambisense is the right criterion and the data support it.
Of the 320 families with a hit, 277 have hits on both strands and 272 have the
same CM on both strands; by E-value the ambisense counts are 272 at 1e-3, 257
at 1e-5, 180 at 1e-8 and 108 at 1e-10. Same-CM-both-strands at E <= 1e-5 gives
257 families. That 272 of 320 is 85% independently reproduces the 85% of known
loci that have another known locus at their rod partner.

Requiring ambisense excludes single-strand ribozymes, so sensitivity measured
on this set is sensitivity on ambisense elements and should not be generalised.

## Synthetic rods: a specificity probe, not a background

Generating rod-like structures and pairing letters into them is easy, and
screening the result with RNAfold is a sound check. It still cannot supply a
false-positive rate, because both round-1 features break, in opposite
directions.

`structure` becomes a dial. It is RNAalifold consensus pairs across a FAMILY,
so synthetic families need evolved members, and the compensatory substitution
rate is a free parameter. Raise it and the families show strong covariation and
score high; lower it and they separate trivially. The resulting FP rate is the
one chosen, so it measures the generator.

`recurrence` is trivially zero. It is a cross-cluster nhmmer outlier ratio, so
it fires when a window's model finds relatives in OTHER clusters. Independently
generated families share no ancestry, so recurrence is zero by construction and
they separate trivially, underestimating the FP rate and inflating precision.
Real non-ribozyme rod families do have cross-cluster relatives. Supplying that
would mean simulating a phylogeny of circles with realistic homology depth
across families, which is many guessed parameters.

What synthetic rods can do is answer a question real data cannot touch: does
rbzness detect ribozymes, or any conserved structured element embedded in a
rod? A synthetic rod carrying a deliberately inserted, compensatorily conserved
hairpin that is definitely not a ribozyme is the control that separates those,
because anything conserved and structured in a real rod might be a ribozyme not
yet annotated. If the score fires as hard on that as on real ribozymes, the
feature is structural conservation and the claim needs restating.

## The resolution: mask dez against itself, and split the problem in two

The search for one background that answers everything was the mistake. A screen
does two different things and each has a negative set of its own.

  stage 1   is this circle VLE-like?      negatives: all other ROD circles
  stage 2   where is the ribozyme in it?  negatives: CM-free windows of the
                                          SAME families

Stage 2 is dez masked against itself. The negatives are windows of the same
families, so length, within-family identity, flatness, family size, composition
and real cross-cluster homology all match by construction, and recurrence still
means something, which it would not for synthetic families. Nothing had to be
built; the grid was already labelled.

Masking has to be stricter than the manifest's on_target flag, which is a
coverage threshold. 4,116 windows are on target, 13,488 list no CM at all, and
180 are flagged no while still overlapping a hit by up to 0.498 of their width.
Those 180 hold part of a ribozyme and are dropped rather than counted as
negatives.

| | |
|---|---|
| positives, on a CM hit | 4,116 |
| negatives, no CM at all | 13,488 |
| dropped, partial overlap | 180 |
| base rate | 23.4% |

This also fixes the resolution problem that blocked every tail measurement:
13,488 negatives resolve a false-positive rate to 7.3e-5, against 1/257 =
0.0039 for the 258-family background, about 53 times finer.

Results, with rbzness as committed:

| precision | recall |
|---|---|
| 50% | 61.2% |
| 70% | 41.3% |
| 80% | 33.8% |
| 90% | 23.4% |

Per family, which is what a user sees: the top-ranked window is a ribozyme for
112 of 129 families, 86.8%, and a ribozyme is in the top 3 for 118 of 129,
91.5%.

Two limits. It measures localisation inside a VLE, not the genome-wide
false-positive rate, which is stage 1's job. And the negatives are conservative,
because a VLE's non-ribozyme regions carry other functional signal, replication
elements, the ambisense ORF, processing sites, so they are harder than a true
null. Against that, structure and recurrence were chosen while looking at dez,
so the numbers are optimistic in the other direction; the 320 CM-positive
rod-like ROD families are an independent positive set and have not been used.

Scripts: py/rbz_dez_masked.py, bash/dez_rbz_masked.bash, output in
dez_rbz_masked/.

## recurrence is not broken, but structure has no tail

The top-scoring CM-free windows are almost pure recurrence, 24.3, 18.8, 17.5,
with structure at or below zero, which suggested recurrence was counting rod
reverse-complementarity as homology. Cross-cluster reach does split almost
exactly evenly by strand, 38,359 plus against 38,787 minus.

That hypothesis is wrong. Rebuilding outlier from one strand at a time:

| feature | AUC | recall at 50% precision |
|---|---|---|
| structure | 0.7218 | 0.0% |
| recurrence, both strands | 0.7208 | 55.6% |
| recurrence, plus only | 0.7170 | 56.4% |
| recurrence, minus only | 0.7095 | 51.8% |

Minus-strand reach discriminates nearly as well as plus, and the minus share of
reach is 0.50 for ribozyme and non-ribozyme windows alike. The even split is
redundancy, not contamination: a rod matches its own reverse complement, so each
homologous cluster is found twice. Dropping minus hits changes almost nothing.

The real finding is in the first row. structure and recurrence have the same
AUC to within 0.001, and structure has NO usable tail: 0% recall at 50%
precision on its own, against recurrence's 55.6%. AUC averages over every
threshold and a screen only runs in the tail.

That matters because the earlier weight sweep was scored on AUC and preferred
w = 0.75 toward structure. Re-swept on recall at fixed precision, masked dez,
5-fold cross-validated by cluster:

| w, structure | recall at 50% | at 70% | at 80% |
|---|---|---|---|
| 0.0 | 55.1% | 46.0% | 40.0% |
| 0.3 | 59.3% | 46.1% | 39.6% |
| 0.5, committed | 61.2% | 41.3% | 33.8% |
| 0.75, the AUC pick | 55.5% | 26.1% | 19.1% |
| 1.0 | 0.0% | 0.0% | 0.0% |

Adopting the AUC pick would have cost 15 points of recall at 70 to 80%
precision. Cross-validated picks are w about 0.6 at 50% precision and about 0.2
at 70 to 80%. Family-level localisation is insensitive across the whole range
below 0.7, top-1 85 to 87% and top-3 91.5%, and only collapses at w = 1.0,
where top-1 falls to 59.7%.

Recommendation: keep the unweighted mean for family-level work, and use w about
0.3 when operating at high precision on windows, which gives up 2 points at 50%
precision to gain 5 to 6 at 70 to 80%. Do not adopt the AUC-chosen weight. This
is the third time in this thread that an AUC comparison has pointed the wrong
way about the tail.

Scripts: py/rbz_recurrence_strand.py, py/rbz_weight_sweep_precision.py.

## Does the window score generalise beyond hammerhead?

dez cannot really answer this, and that is the most important limit on the
masked-dez result. 119 of its 129 families and 3,920 of its 4,116 positive
windows carry hhr_all_270322. The de novo claim rests on 10 families:
new_vs5 (5), hairpin-meta (4), twister-P1 (2), one family counted twice because
it carries two CMs.

Raw top-1 looks much worse for those 10, 6/10 = 60% against 106/119 = 89%,
Fisher p = 0.027. Two confounds were tested and they point opposite ways.

Family size is REFUTED as an explanation. More windows should mean more chances
for a false positive to outrank the ribozyme, but hammerhead top-1 RISES with
size, 91% below 80 windows to 100% above 130, so size-matching raises the
expectation for the others to 93% rather than lowering it.

Base rate is real and is the answer. A hammerhead family has 30.4% of its
windows positive against 16.9% for the others, so the top window is nearly twice
the target to hit. Correcting for it:

| group | families | top-1 | chance | lift | pooled AUC | within-family AUC |
|---|---|---|---|---|---|---|
| hammerhead | 119 | 89% | 30.4% | 2.93x | 0.7908 | 0.7874 |
| all others | 10 | 60% | 16.9% | 3.56x | 0.8025 | 0.7377 |

The gap reverses on lift and on pooled AUC, which is base-rate independent, and
goes the other way on within-family AUC. With 10 families none of these
differences carry weight. What they do rule out is a collapse: the score is not
a hammerhead detector that merely looks general. The practical consequence is
real though, and it is not a measurement artifact: a rare-type ribozyme occupies
a smaller share of its element, so the top window is a harder target, and the
honest headline for a non-hammerhead family is nearer 60 to 80% than 89%.

The fix is more non-hammerhead families, and they exist. Of the 320 CM-positive
rod-like ROD families, 17 carry no hammerhead CM at all: 8 delta-virus ribozyme
families (DVR4 with dvr_rdva2), 7 twister (Twister-P5, twister-P1, twister-P3),
Twister-sister, and new_vs5. Delta ribozymes and Twister-sister do not appear in
dez at all. Adding them would take the non-hammerhead test from 10 families to
27 and cover three types the current benchmark cannot see.

That needs a window grid for those families, which is the align, RNAalifold,
nhmmer and fold pipeline, and it comes with a known handicap: those families were
picked at max_id 100 and sit at 98.7% median identity, so RNAalifold has almost
no covariation to work with and structure should be expected to fail there for
reasons unrelated to generalisation. recurrence does not depend on within-family
diversity in the same way, and recurrence is what carries the tail, so the test
is still worth running, reported per feature rather than through rbzness alone.

Scripts: py/rbz_masked_by_cm.py, bash/dez_rbz_masked_by_cm.bash, output in
dez_rbz_masked/by_cm_family.tsv.

## Why structure has no tail, and why it cannot be fixed by residualising harder

The tail behaviour of the two features is not a close call. Ranked on the masked
dez benchmark at a 23.4% base rate:

| | top 50 | top 200 | top 1000 |
|---|---|---|---|
| structure | 32.0% | 34.0% | 37.1% |
| recurrence | 100.0% | 98.5% | 91.1% |

structure's best 50 windows are barely above the base rate. Its AUC of 0.7218
is earned entirely in the bulk of the distribution, and it has no
high-confidence regime at all.

The apparent cause was a residual rod-end artifact. structure's top windows sit
at median end_dist 0.34 to 0.41 against 0.505 overall, biased toward rod ends,
while recurrence's sit at 0.64 to 0.68, away from them. A window at a rod end
contains both halves of the duplex and folds well for reasons that have nothing
to do with function, which is what the linear residualisation on end_dist and
self_paired is meant to remove, and it evidently does not remove it.

Residualising non-parametrically instead, z-scoring within (width, end_dist
decile, self_paired tercile) bins, makes it WORSE, not better: AUC falls to
0.6711, the top 50 drops to 22.0%, at the base rate, and the combined score
falls from 61.2% to 48.8% recall at 50% precision and to zero at 70%.

The reason is that end_dist is not purely a nuisance variable. Where a ribozyme
sits in the rod is itself informative, so conditioning on position removes
genuine signal along with the artifact. structure's weak tail is therefore
intrinsic, not a correctable bias. A plausible mechanism is that the dez
families are too conserved for RNAalifold covariation to say much, and that a
rod's duplex dominates the consensus structure at every window regardless.

What structure does contribute is confined to the moderate-precision regime.
Recurrence alone gives 55.1% recall at 50% precision; adding structure at
w = 0.5 raises that to 61.2%. At 70 to 80% precision it adds nothing at all,
46.0% to 46.1% and 40.0% to 39.6%. That is exactly the shape the weight sweep
found and is why the precision-optimal weight moves toward recurrence as the
precision target rises.

## The merged dez + ROD positive set, and why it cannot test generality

The plan was to merge dez with the CM-positive ROD circles, cluster from
scratch so cross-assembly duplicates collapse at dereplication rather than
having to be detected, and then stratify results by ribozyme type. The merge
is the right construction and it ran. The result is a clear negative, and the
reason matters more than the number.

Input: 52,757 dez circles plus the 6,903 CM-positive members of the 720
rod-like ROD families, 59,660 sequences. Dereplication at 97% gave 11,333
sequences against 10,944 for dez alone, so the ROD positives contributed about
389 novel centroids and are roughly 94% redundant with dez.

Clustering at min_id 60, min_size 8 gave 141 families against dez's 129:

| | dez alone | merged |
|---|---|---|
| families | 129 | 141 |
| hhr_all_270322 | 119 | 132 |
| new_vs5 | 5 | 5 |
| hairpin-meta | 4 | 4 |
| twister-P1 | 2 | 2 |
| no hammerhead | 10 of 129 | 9 of 141 |

Every one of the 12 added families is hammerhead. The non-hammerhead families
are the same ones dez already had. Not one of the 17 non-hammerhead ROD
families, the delta-virus and twister ones that motivated the whole exercise,
survived into the merged set.

Tracing where they went settles it. The 317 ROD circles carrying DVR4,
dvr_rdva2, Twister-P5, twister-P3 or Twister-sister all entered the merged
FASTA. Dereplication collapsed them to 17 distinct elements. All 17 were then
dropped at clustering, along with 9,119 of the 11,333 nr97 sequences, 80% of
them, which could not form a family of 8 members at 60% identity.

So this is not a parameter to tune or a bug to fix. It is the diversity wall
again, in the place where it does the most damage. The window pipeline needs a
family: an MSA for RNAalifold to find covariation in, and cluster structure for
recurrence to reach across. A ribozyme-bearing circle with no diverged
relatives cannot supply one, and 96.3% of ROD centroids have no relative
anywhere in the 60 to 97% band.

That explains the hammerhead dominance rather than merely restating it. dez is
92% hammerhead not because hammerheads are 92% of circular ribozymes, but
because hammerhead-bearing elements are the ones that come with eight or more
diverged relatives. The method selects for well-sampled, abundant families
before it scores anything, and known ribozyme CMs are just a readout of the
same sampling.

The strategic consequence is the important part. A family-based round 1 will
systematically miss exactly the elements a de novo search is for: rare and
novel ones, which by definition do not arrive with a ready-made family. The
single-sequence stage, flatness and pct_bulge, has no such requirement, which
is an argument for carrying more of the load there and for treating the window
stage as a localiser applied after a VLE is already in hand, not as a
discovery step. Testing generality across ribozyme type needs either a source
with deeper sampling of non-hammerhead families, or a round 1 that does not
require a family at all.

Scripts: bash/dez_rod_merged.bash, with dez_denovo.bash parameterised by
DENOVO_SRC and DENOVO_OUT. Output in dez_rod_denovo/.

## The old family-level result was inflated by the search database

rbzness_summary.png scored 130 ribozyme-bearing families against 257 CM-negative
ROD families at AUC 0.78. Rebuilt against the broad VLE collection's 391
CM-negative families, AUC is 0.54, barely above chance. See
vle_window_grid/null_comparison.png.

The cause is not the new negatives being harder in some vague sense. It is that
the old benchmark scored positives and negatives against DIFFERENT databases:

| grid | clusters | ribozyme-bearing | searched against |
|---|---|---|---|
| dez, the positives | 129 | 129 of 129 | own db, 2,000 seqs |
| background rep1 | 129 | 1 of 129 | own db, 1,941 seqs |
| background rep2 | 129 | 0 of 129 | own db |
| VLE, the new grid | 589 | 198 of 589 | ONE shared db, 9,440 seqs |

recurrence is defined as how far a window's profile reaches into OTHER clusters.
In the old setup every other cluster available to a dez window carried a
ribozyme, and almost none available to a background window did. A dez window
finds its homologues everywhere; a background window has nothing shared to find.
That gap is a property of the two databases, not of the windows, and it was
being read as signal.

The per-feature numbers confirm the mechanism rather than merely being
consistent with it. Window level, three-way labels:

| feature | masked dez | VLE |
|---|---|---|
| structure | 0.7218 | 0.6818 |
| recurrence | 0.7205 | 0.5896 |
| rbzness | 0.7913 | 0.6657 |

recurrence is the feature the asymmetry would inflate, and recurrence is the one
that collapses, from 0.72 to 0.59. Its tail disappears entirely: on dez it held
100% precision over the top 50 windows and 55.6% recall at 50% precision, and on
VLE it reaches 50% precision nowhere. structure, which the dez analysis found
tail-useless and which prompted a recommendation to weight toward recurrence,
now holds up better than recurrence does. That recommendation is withdrawn; the
weight has to be re-swept on a shared-database benchmark.

Two caveats on the comparison, because the two grids differ in more than the
database. The VLE base rate is 5.0% against dez's 26.8%, so reaching any fixed
precision is harder and the 0% recall figures partly reflect that; AUC does not
depend on the base rate and still drops. And the CM-negative VLE families may
hold undiscovered ribozymes, obelisks especially, which would depress the
measured AUC without the features being at fault. Neither caveat explains why
recurrence falls three times as far as structure.

What survives is localisation. Within a family already known to carry a
ribozyme, the top-ranked window is a ribozyme for 76.1% of the 138 CM-positive
VLE families and one is in the top 3 for 82.6%, against a 5.0% base rate. Lower
than the 92.0% and 94.4% on masked dez, but far from chance. The pipeline works
as a localiser once a VLE is in hand, which is stage 2; the claim it cannot
support is the family-level discrimination of stage 1.

Scripts: py/rbz_null_comparison.py, bash/vle_window_grid_finish.bash. Figure:
vle_window_grid/null_comparison.png.

## Localisation: finding the ribozyme in a circle known to carry one

The family-level question collapsed to AUC 0.54 against a shared-database null.
This is the other question, and the one a curator faces: the circle is known or
assumed to carry a ribozyme pair, so the only problem left is which window holds
it. Scoring is WITHIN each family and never pooled, because a pooled figure
rewards ranking an easy family above a hard one, which is detection again, and
lets one large family dominate.

138 VLE families have both a clean positive window and clean background, 3,797
positive and 13,797 background windows, median 89 windows per family.

| feature | within-family AUC | top-1 | top-3 | top-5 | top-10 |
|---|---|---|---|---|---|
| rbzness | 0.7210 | 76.1% | 82.6% | 86.2% | 92.0% |
| structure | 0.7537 | 65.2% | 79.7% | 84.8% | 93.5% |
| recurrence | 0.5976 | 73.9% | 77.5% | 84.1% | 88.4% |
| random | 0.5 | 31.4% | 61.7% | 75.2% | 88.1% |

The random row is the point. It is computed per family from that family's own
window and positive counts, and it is high because a ribozyme locus is covered
by many overlapping windows, 5 widths times several offsets, so 21.6% of all
windows are positive and finding ANY positive window is intrinsically easy. By
k = 10 every feature has converged with random. The usable advantage lives
entirely at the top of the ranking.

Stratifying by how much of a family the ribozyme occupies separates the cases
where the score matters from the ones where random already succeeds:

| positive density | families | rbzness top-1 | random top-1 | lift |
|---|---|---|---|---|
| < 10% | 15 | 33.3% | 5.0% | 6.6x |
| 10 to 25% | 40 | 62.5% | 16.7% | 3.7x |
| 25 to 50% | 63 | 93.7% | 37.6% | 2.5x |
| > 50% | 20 | 80.0% | 60.9% | 1.3x |

The lift is largest exactly where the task is hardest, which is the right shape,
but absolute performance there is weak: when the ribozyme is under a tenth of
the element, the top-ranked window is right only a third of the time. The
aggregate 76.1% is carried by the 63 families where a random pick already scores
37.6%, so quoting it alone would overstate what the score does.

Two further cautions. The score ranks the ribozyme BELOW background in 15% of
families for rbzness and 14% for structure, so for roughly one circle in seven
it actively misleads. For recurrence that is 36%, over a third, which is
consistent with its collapse once positives and negatives share a database.

structure now has the best within-family AUC, 0.7537 against rbzness 0.7210 and
recurrence 0.5976, while having the worst top-1 at 65.2%. It ranks better
overall but less sharply at the very top, so the unweighted mean is doing real
work here rather than being a default worth replacing with either feature alone.

Scripts: py/rbz_localisation.py. Figure: vle_window_grid/localisation.png,
numbers in vle_window_grid/localisation.tsv.

## Tested and negative: invariant-but-unpaired columns

Every feature in the score measures STRUCTUREDNESS. structure asks whether a
family agrees on a fold, recurrence whether a window has relatives elsewhere,
the MFE Z-score whether a window folds better than its shuffles. A conserved rod
duplex satisfies all three, which is why the background is hard.

None asks what makes a ribozyme a ribozyme. A self-cleaving ribozyme is a few
near-invariant nucleotides in a precise arrangement, and they are mostly NOT
base-paired: the hammerhead core sits in junctions and loops while the stems
around it vary freely so long as they keep pairing. So the catalytic signature
should be sequence invariance that base pairing does not explain, and in a rod
the opposite should hold, conserved because paired, with loops the least
conserved part. The feature is then

    mean conservation of unpaired columns - mean conservation of paired columns

negative for rod background, near zero or positive for a catalytic core. It is
intrinsic to one window's own alignment, so it is immune to the database
asymmetry that inflated recurrence and to the rare-family ceiling any abundance
statistic has by construction. It also turns the earlier covariation failure
into a signal rather than merely coexisting with it: covariation needs
substitutions at paired positions and a catalytic core has none to offer, so
invariance is not the absence of the signal, it is the signal, measured on the
columns covariation must ignore.

It does not work. 900 positive and 900 background VLE windows, capped at 8 per
family, folded with RNAalifold:

| feature | AUC |
|---|---|
| unpaired minus paired conservation | 0.4570 |
| invariant unpaired columns per column | 0.4934 |
| conservation of unpaired columns | 0.4661 |
| structure, same windows | 0.5986 |
| recurrence, same windows | 0.5582 |

At chance, and the contrast runs slightly the wrong way, -0.125 for positives
against -0.108 for background.

It is not starved for divergence, which was the obvious excuse. Split by how
conserved the window is overall, the contrast scores 0.4571 in the most diverse
quartile and 0.5516 in the most conserved, so if anything it does better where
there is LESS variation, the opposite of what starvation predicts.

One real limit on that conclusion. Conservation of unpaired columns runs from
0.703 at the 10th percentile to 0.874 at the 90th, so even the diverse quartile
is 71% conserved. Clustering at 60% identity guarantees similarity, and we never
observe a family whose stems have actually diverged. The idea is refuted for
alignments we can build, not for the underlying biology.

Script: py/rbz_catalytic_core.py. Data: vle_window_grid/catalytic_core.tsv.

## The high-precision tail was entirely recurrence

AUC hides tails, which this thread has established three times, so the null
correction needs restating in tail terms. Measured on dez, using only INTRINSIC
features, structure and the de-confounded MFE Z-score, neither of which touches
the cross-cluster database, so the asymmetry does not apply to the comparison:

| score, base rate 23.1% | top-50 precision | lift | recall at 50% precision |
|---|---|---|---|
| structure | 32.0% | 1.4x | 0.0% |
| Z alone | 40.0% | 1.7x | 0.4% |
| structure + Z | 48.0% | 2.1x | 8.9% |
| recurrence, inflated | 100.0% | 4.3x | 54.8% |

Every usable tail rbzness ever had came from recurrence, and recurrence is the
feature that collapses once positives and negatives share a database. The
intrinsic features have no tail worth having: structure + Z never reaches 70%
precision at any depth, and this is dez, the easier set. On VLE with the shared
database nothing reaches 50% precision anywhere.

Adding Z to the score was proposed on the strength of structure + recurrence + Z
scoring AUC 0.8071 against 0.7901. That proposal is withdrawn. The comparison
was run on dez and rests on the inflated recurrence, and the honest intrinsic
gain, 32% to 48% top-50 precision, moves from a worthless baseline to an
unusable one. Computing Z over the 81,127 VLE windows is not worth the hours.

## The benchmark base rate flatters every number in it

A deeper problem with reading precision off these benchmarks. The dez window base
rate is 23.1% and VLE's is 5.0%, because both start from curated sets already
known to be dense in ribozymes. A de novo scan over the 11.3M ROD contigs has a
base rate orders of magnitude lower, and precision falls roughly as base rate
times lift, so a 2x lift is worth nothing there.

This also reprices the project's stated target of 90% sensitivity at 25%
precision. At a 23.1% window base rate, flagging EVERY window scores 23.1%
precision at 100% sensitivity, so the target sits essentially at the base rate
and is not a meaningful bar on this benchmark. Quote lift against the base rate,
and state the base rate, or the number means nothing.

What survives all of this is narrow: localisation within a circle already known
to carry a ribozyme, 6.6x lift in the stratum where the ribozyme is under a tenth
of the element. The discriminative per-window approach has failed and no feature
now in hand rescues it.

## What this means for the design

The background is a mixture and always was. Labelling every family by whether
a CM finds a ribozyme in it, and pooling the positives whatever their source,
is the right response and is already what the pipeline does.

A rodness-matched background with dez-like diversity does not exist in ROD, so
the usable options are both second-best:

- run against the 400 CM-negative rod-like families and report a LOWER BOUND.
  Both confounds run the conservative way: a near-identical family scores
  HIGHER on structure, attempt 1 gave median 11.0 consensus pairs at W=50
  against dez's 3.0, so FPs score high and precision comes out pessimistic; and
  the CM-negatives certainly contain undiscovered positives, counted as FPs.
  An earlier note in this file called such a run a measurement of the artifact.
  That was too strong: the direction is known, so the number is a real bound.
- keep the current identity-matched background and carry the rodness mismatch
  as a stated limitation, which is where the committed results stand.

Whatever is chosen, the rodness of the final families must be measured AFTER
dereplication rather than taken from the screen: the current background was
depleted to 0.4% dez-like where random ROD clusters are 6 to 7%, and the step
responsible has never been identified.
