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

## How the window boundaries were chosen

This matters more than it looks, so the exact rule, which is `get_windows()` in
`rod_window_cm_search.py`:

1. **A fixed grid.** 80 nt of reference coordinates every 20 nt, so windows start
   at reference position 1, 21, 41 and so on: 81 candidate positions over the
   1680 nt reference. The boundaries are a grid and nothing else. No feature of the
   sequence moves them.
2. **Consensus partner per position.** For each column, every sequence's RNAfold
   structure votes for the column it pairs with, or for unpaired. The winner is kept
   only if at least 60% of the 702 sequences agree (`--pairing-consensus-column-pct
   60`, lower than the 75% the MSA figure draws, to cover more of the rod). A
   position has a partner only if the winning vote is a pair.
3. **Keep a window if at least half of it is paired**, 40 of 80 positions
   (`--min-paired-pct 50`). This rejects 37 of the 81 positions.
4. **Keep it only if those partners are in one place**, spanning no more than
   twice the window, 160 nt, so the window faces one arm rather than being spread
   over the rod. This rejects 3 more.

41 windows survive, covering 70% of the rod, and 8 of them overlap an annotated
ribozyme by at least half their length.

**Nucleotide conservation plays no part in choosing the windows.** It is computed
per window afterwards and used only to rank and plot. That is worth stating because
the conservation result below would be circular otherwise: the windows were picked
by pairing alone, and conservation then sorted the ribozymes to the top of them.

**The consensus paired blocks are not used either**, although the shared module
computes them and the MSA figure draws them. At a 60% consensus they give 15 blocks,
so 30 arms, with lengths 7, 8, 16, 18, 25, 25, 28, 39, 41, 42, 46, 47, 65, 118 and
189 nt. A CM built from a 7 nt arm says nothing and a 189 nt arm is not comparable
with an 85 nt ribozyme, and the entire experiment is a comparison of bit scores and
E-values between windows, which needs them to be the same size. A fixed grid buys
that comparability at the price of boundaries that fall wherever they fall.

**That price is real**, and it is the boundary sensitivity reported further down:
the grid window 681-760 scores Z = -3.11 while the exactly annotated ribozyme
687-771 scores -1.58, at the same MFE. A design that chose boundaries from the data
would not have this problem, but it would need a different null.

**The combination of pairing and conservation was never tested.** If conservation
is used to *choose* windows it can no longer be used to *score* them, so that design
needs held-out scoring: pick the windows with conservation, then rank them with
something else, the unwound MFE Z-score for instance. Picking the boundaries by
conservation alone, or growing a window outwards from a conservation peak until it
falls below a threshold, would be the natural thing to try next and would remove
the grid artefact at the same time.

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

**Conservation does nearly all of the work, and the MFE Z-score adds almost
nothing to it.** As a ranking of the 41 windows for the 8 that overlap a ribozyme:

| statistic | AUC |
|---|---|
| nucleotide conservation | **0.975** |
| complementarity | 0.949 |
| MFE Z-score, better strand | 0.758 |
| partner arm bit score | 0.286 |

and the Z-score adds nothing *conditional* on conservation: among the 12 most
conserved windows, 8 of them ribozyme and 4 not, ranking by Z gives AUC 0.625 from
32 pairs, which is not distinguishable from chance. The window ranked second by
conservation, 701-780, is a ribozyme window with Z = +0.08, and the best non
ribozyme window by Z, 781-860 at -2.32, is one place below. Conservation costs
seconds from the MSA; the Z-scan cost about 6 minutes and the CM pipeline 15.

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

1. **Take the most conserved windows as the candidates.** This is the decision the
   numbers above support: conservation alone, from the MSA, in seconds, with no
   folds, no CMs and no calibration. Everything else here is either dominated by it
   or dominated by the rod. The open question is not whether it ranks ribozymes
   highly, it does, but whether it points at an element or at a neighbourhood, and
   that is what the diverse dataset has to settle.
2. **Keep the MFE Z-score, but as confirmation on a short list, not as a scan.** It
   is the only statistic here that a rod cannot produce by itself, which is worth
   something when a candidate has to be defended, and on ten candidate windows it
   costs seconds. Run it at several lengths, 60, 80, 100, 120 nt at a 10 nt step,
   taking the best Z per position, which is the standard use and removes the
   boundary artefact above. Do not run it over a whole genome to generate
   candidates.
3. **Ask for conserved structure, not just stable structure.** A rod window's local
   fold is not under selection, so it should show no covariation; a ribozyme's
   should. RNAalifold's covariance term did not separate them here (-25.6 for the
   genomic ribozyme against -26.3 for window 1601-1680, which is not one), but
   R-scape on each window's unwound alignment is the proper test, is cheap, and is
   the most likely thing to separate a ribozyme from a merely conserved region.
4. **Compare across families, not across the rod.** The signal that actually
   defines an HDV-like ribozyme is that the same fold recurs in unrelated genomes.
   Building CMs from windows of many VLE families and searching them against each
   other asks that question, and has no complementarity confound, because two
   different genomes' rods are not each other's partner arms.

## Honest summary

The cross arm CM test failed, and on HDV it could not have succeeded in an
interpretable way. Of the things that did rank the genomic ribozyme first, the
unwound MFE Z-score is the only one that a rod cannot produce by itself, and even
that one missed the antigenomic ribozyme.
