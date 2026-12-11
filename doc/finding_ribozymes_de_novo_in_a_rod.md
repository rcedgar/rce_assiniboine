# Finding ribozymes de novo in a rod

A warmup on GenBank Deltavirus, where the answer is known: there are two HDV
ribozymes, one on each strand, and cmscan annotates them in nearly every genome.
The question is whether anything we can compute from an MSA and its folds alone
would have found them.

The idea tested here: a rod is a long imperfect duplex, so every window of it is
base paired to a partner window across the rod. Take a window out of the rod and
let it fold on its own, "unwound". If the two arms of some pair both fold into the
same structure when unwound, that pair is doing something a rod does not need, and
a ribozyme is exactly such a thing. The test is to build an Infernal CM from one
arm's columns, with its unwound structure, and search for it in the other arm.

## Scripts

```bash
bash/deltavirus_rbz_de_novo.bash            # the whole experiment, ~15 min
```

which runs, on `deltavirus/msa_clusters/min_id60_rotated/cluster1`:

| script | what it does |
|---|---|
| `py/rod_window_cm_search.py` | cuts the rod into windows, folds each one unwound with RNAalifold, builds and calibrates a CM per window, searches all 702 genomes, maps the hits back to reference coordinates and splits them into the window itself, its partner arm, and elsewhere |
| `py/rod_window_mfe_zscore.py` | the control the rod cannot fake: folds each window on its own, each strand separately, against 20 dinucleotide shuffles of each sequence |
| `py/plot_rod_window_cm.py` | the figure and `ranked_windows.tsv` |
| `py/msa_pairing.py` | the shared consensus-pairing code, lifted out of `visualize_msa_and_gff.py` |

Outputs are in `deltavirus_rbz_de_novo/`: `windows.tsv`, `hits.tsv`,
`mfe_zscore.tsv`, `ranked_windows.tsv`, `rod_window_cm.png`, and the Stockholm, CM
and cmsearch files per window in `cm/`.

Windows are 80 nt of reference coordinates every 20 nt, kept only if at least half
of their columns have a consensus partner (at a 60% consensus, lower than the 75%
the MSA figure draws, to cover more of the rod). That leaves 41 windows over 70%
of the rod, of which 8 overlap an annotated ribozyme by at least half their length.

## The cross arm test does not work

**No window's CM finds its partner arm.** Not the ribozymes, not anything else.

| model | its own window | its partner arm | anywhere else |
|---|---|---|---|
| `w0681` genomic ribozyme, 681-760 | 702 seqs, median 104 bits, best E 3e-20 | 694 seqs, median 9 bits, best E 2.6 | median 11 bits, best E 1.1 |
| `w0821` antigenomic, 821-900 | 702 seqs, median 103 bits, best E 1e-18 | 701 seqs, median 20 bits, best E 0.014 | median 9 bits, best E 0.61 |

Those numbers are from `cmsearch --max`, every filter off, so this is not the HMM
filter throwing away a structure-only hit. The antigenomic model scores its partner
about twice background, 20 bits against 9, which is the direction the hypothesis
predicts, but it is not significant in any sequence and the genomic model does not
reciprocate. Across all 41 windows the ribozyme windows rank 14th, 21st and 22nd by
partner bit score: no signal at all.

Two reasons, and the second is the one that matters.

**The rod is not complementary enough to carry a CM hit.** Even in the ribozyme
windows, the best in the genome, 75% of letters are in a consensus pair that is
actually complementary in that sequence. Over 80 nt that is not enough for a
calibrated 80 nt CM. This is good news for the controls, because it means a partner
hit would have been real, but it also removes the free signal the test was going to
be measured against.

**For HDV the test is confounded by construction.** The genomic ribozyme, 687-771
on the plus strand, is paired across the rod to 813-899, and the antigenomic
ribozyme is 813-900 on the minus strand. The two ribozymes are the same piece of
the rod read on opposite strands. So "arm A's sequence resembles the reverse
complement of arm B" is predicted *both* by rod complementarity and by the two
ribozymes being structural homologs, and no cross arm measurement can separate
them. Any version of this test on HDV answers a question we cannot interpret. On a
family whose two ribozymes sat at different places in the rod the test would be
meaningful; here it cannot be.

## What does rank the ribozymes at the top

Ranks of the 8 ribozyme windows among the 41, best first:

| statistic | ribozyme window ranks | top 4 windows |
|---|---|---|
| nucleotide conservation | **1, 2, 3, 4,** 6, 7, 8, 12 | 681-760\*, 701-780\*, 821-900\*, 841-920\* |
| complementarity to the partner arm | **1, 2, 3, 4,** 6, 8, 10, 15 | 821-900\*, 681-760\*, 801-880\*, 701-780\* |
| MFE Z-score, better strand | **1,** 3, 5, 7, 9, 19, 23, 33 | 681-760\*, 1601-1680, 781-860\*, 1021-1100 |
| partner arm bit score | 14, 21, 22, 36, 37, 38, 39, 40 | nothing |

\* overlaps an annotated ribozyme. Expected by chance in the top 4: 0.8 of them.

The genomic ribozyme window is first by two of the three statistics that work. Its
unwound MFE Z-score is -3.11 +- 0.10, against about -0.3 for a typical rod window
and -2.5 for the next best window.

## Caveats, which are large

**Conservation and complementarity are regional, not local.** The centre of the
Deltavirus rod, roughly 620 to 950, is the most conserved and the best paired part
of the genome, and the ribozymes are in it. Every window there ranks high, whether
or not it is a ribozyme. These two statistics point at a 300 nt neighbourhood, not
at an 85 nt ribozyme, and on a genome whose conserved core was somewhere else they
would point there instead.

**The MFE Z-score is sensitive to where the window boundaries fall.** Folding the
exactly annotated regions gives *weaker* Z than the 80 nt windows that cover them:

| region | nt | MFE | Z |
|---|---|---|---|
| genomic ribozyme, annotated 687-771 (+) | 85 | -41.3 | -1.58 +- 0.06 |
| window 681-760 (+) | 80 | -41.8 | **-3.11 +- 0.10** |
| antigenomic ribozyme, annotated 813-900 (-) | 88 | -34.0 | -0.35 +- 0.04 |
| window 821-900 (-) | 80 | -33.6 | -1.54 +- 0.06 |

The MFE barely moves; the shuffled distribution does. A de novo scan should
therefore take the best Z over several window lengths and offsets, the way RNAz
does, and should not be read as a statement about the annotated boundaries.

**The Z-score does not pick the strand.** The genomic ribozyme's annotated region
scores -1.58 on its own strand and -1.62 on the other one. At the window level the
preference is in the right direction for both ribozymes, -3.11 against -2.10 and
-1.54 against -0.69, but it is weak. A reverse complement folds about as well as
the original, so this was optimistic.

**The antigenomic ribozyme is not found by any statistic on its own.** Its best
window ranks 5th by Z and its exact region barely folds better than its shuffles.
Only the genomic one stands out.

## Where to go next

1. **Scan at several lengths.** 60, 80, 100, 120 nt at a 10 nt step, best Z per
   position, which is the standard way to use this statistic and would remove the
   boundary artefact above.
2. **Ask for conserved structure, not just stable structure.** A rod window's local
   fold is not under selection, so it should show no covariation; a ribozyme's
   should. RNAalifold's covariance term did not separate them here (-25.6 for the
   genomic ribozyme against -26.3 for window 1601-1680, which is not one), but R-scape on each
   window's unwound alignment is the proper test and is cheap.
3. **Compare across families, not across the rod.** The signal that actually
   defines an HDV-like ribozyme is that the same fold recurs in unrelated genomes.
   Building CMs from windows of many VLE families and searching them against each
   other asks that question, and has no complementarity confound, because two
   different genomes' rods are not each other's partner arms.
4. **Use the rod as a filter, not as the test.** Conservation picks out the core of
   the rod cheaply. Running (1) and (2) only there would cut the work by 4x.

## Honest summary

The cross arm CM test failed, and on HDV it could not have succeeded in an
interpretable way. Of the things that did rank the genomic ribozyme first, the
unwound MFE Z-score is the only one that a rod cannot produce by itself, and even
that one missed the antigenomic ribozyme.
