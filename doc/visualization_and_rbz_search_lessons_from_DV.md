# Lessons from the Deltavirus warmup: MSA visualization and the ribozyme search

Notes to my future self after the December 2026 sessions on `deltavirus/`. GenBank
Deltavirus was a warmup: 702 genomes, the answer known from GenBank and cmscan
annotations, the point being to work out what we could have found without them.
Two threads came out of it, the MSA figures and the ribozyme search, and one clear
next project at the end.

## What is where

| | |
|---|---|
| `py/visualize_msa_and_gff.py` | the MSA figure: annotations, consensus pairing, conservation graphs, ORF grouping |
| `py/msa_pairing.py` | shared: read the MSA, choose the reference, consensus pairing, paired blocks |
| `py/reorf_faa_to_gff.py` | reorf ORFs to GFF |
| `py/rod_window_cm_search.py` | the cross arm CM test |
| `py/rod_window_mfe_zscore.py` | unwound MFE Z-score per window, each strand |
| `py/plot_rod_window_cm.py` | the three panel result figure |
| `bash/visualize_deltavirus_msa_and_gff.bash` | GenBank annotations figure |
| `bash/deltavirus_reorf_gff.bash` | reorf ORFs figure |
| `bash/deltavirus_rbz_de_novo.bash` | the whole ribozyme experiment, ~15 min |
| `doc/resolving_reorf_ORFs_using_nt_MSA.md` | ORFs: how to group them, is a consensus ORF a gene |
| `doc/finding_ribozymes_de_novo_in_a_rod.md` | the ribozyme experiment in full |
| `doc/genbank_misannotated_DV_wrong_strand.md` | OQ863057-60 are chimeras, exclude them |

## Visualization

**Project the MSA onto a reference sequence.** One pixel is one of its nucleotides,
so the x axis is a real coordinate and a scale can go above and below the figure.
The reference is chosen automatically: fewest gaps in the columns where most
sequences have a letter, then fewest hidden letters. For cluster 1 it is
`PZ211834.1`, missing 16 of 1692 majority columns and hiding 2.4% of the other
sequences' letters in insertions. `--reference none` goes back to alignment
columns.

**Every coordinate in a figure or a doc is in that reference.** Changing the
reference renumbers all of it, which already happened once: the delta antigen ORF
went from `- 1653-1010` in display columns to `- 1598-957`. Say which sequence the
numbers belong to, every time.

**Verify a layout change by byte-comparing the PNG.** Refactors that must not
change the picture (moving the pairing bar, lifting code into `msa_pairing.py`)
were all checked with `cmp` against the previous file. It catches what eyes do not.

**Verify a drawing by locating the thing independently.** All 1403 cmscan ribozyme
annotations were confirmed at the right columns by searching each annotation's
original subsequence in its MSA row. Reverse complement handling was checked on a
hand made 7 nt example. Conservation was recomputed a second way, max difference
1e-16.

**Group ORFs on the stop, not the start.** Of 702 sequences, 411 stop at 957 and
281 at 1014, 10 elsewhere; starts are spread over 1598, 141, 155 and more. Groups
are then split by reading frame and merged again if they agree in frame, which is
what makes the two delta antigen editing forms come back as one ORF. The frame test
must take the window at the ORF's 3' end, which for a minus strand ORF is at *low*
column numbers; getting that backwards gave a confidently wrong answer once.

## The ribozyme search: what failed and why

The idea was: a rod is a duplex, so every window is paired to a partner window
across it; if both arms fold into the same structure when unwound, that is
something a rod does not need. Build a CM from one arm with its unwound structure,
search for it in the other.

**It fails, completely.** No window's CM finds its partner arm. The genomic
ribozyme window scores 9 bits median on its partner against 11 on background, best
E 2.6. Confirmed with `cmsearch --max`, all filters off, so it is not the HMM
filter discarding a structure-only hit.

**Two reasons, and remember the second one.**

1. 75% complementarity over 80 nt, the best in the genome, is not enough to carry a
   calibrated CM hit. The rod does not leak into the test, which is good for the
   controls and leaves nothing to measure.
2. **On HDV the test was unanswerable by construction.** The genomic ribozyme,
   687-771 on the plus strand, is paired across the rod to 813-899; the antigenomic
   ribozyme is 813-900 on the minus strand. The two ribozymes are *the same piece of
   rod read on opposite strands*. So "arm A resembles the reverse complement of arm
   B" is predicted both by rod complementarity and by the two ribozymes being
   homologs, and no cross arm measurement can tell those apart. Check this geometry
   first on any new family: if the two ribozymes are rod partners, do not run this
   test.

**The MFE Z-score of the unwound window works, partly.** The genomic ribozyme
window is first of 41 at Z = -3.11 +- 0.10, against about -0.3 for a typical rod
window. It is the only statistic here that a rod cannot produce by itself. But it
missed the antigenomic ribozyme (best window 5th), it does not pick the strand
(the annotated genomic region scores -1.58 on its own strand and -1.62 on the
other), and it is very sensitive to where the window boundaries fall: the exactly
annotated 687-771 scores -1.58 while the 80 nt window covering it scores -3.11, at
the same MFE. The shuffled distribution moves, not the fold. Scan several lengths
and offsets and take the best, the way RNAz does.

## Nucleotide conservation looks like the real signal

By eye on the MSA figure, and in the numbers, the ribozymes are where nucleotide
conservation is highest. Windows of 80 nt on a fixed 20 nt grid, kept if half their
positions have a consensus partner facing one arm, ranked by conservation. The
windows were chosen by pairing alone, with no reference to conservation, so this
ranking is not circular:

| cutoff | windows | overlap an annotated ribozyme |
|---|---|---|
| >= 98% | 1 | 1 |
| >= 97% | 4 | **4** |
| >= 96% | 6 | 5 |
| >= 95% | 7 | 6 |
| >= 94% | 8 | 7 |

At 97% the detector returns four windows, 681-760, 701-780, 821-900 and 841-920,
and they are exactly two windows over each of the two ribozymes. The one that
drops in at 96%, 861-940, overlaps the antigenomic ribozyme by just under half its
length, which is why it misses the "ribozyme" label by a nucleotide.

Two things make this more interesting than it first looks:

- **It beats the protein-coding gene.** The delta antigen ORF, 957-1598, is under
  strong selection, but its 12 windows sit at 84.9-92.0% nucleotide conservation,
  below every one of the 8 ribozyme windows at 92.7-98.2%. Nucleotide conservation
  preferentially marks elements selected at the RNA level, because a coding
  sequence can take synonymous change and a ribozyme cannot.
- **It needs nothing but the MSA.** No folds, no CMs, no calibration, no Infernal.
  Seconds, not fifteen minutes.
- **It does almost all of the work by itself.** Ranking the 41 windows for the 8
  that overlap a ribozyme: conservation AUC 0.975, complementarity 0.949, MFE
  Z-score 0.758, partner arm bit score 0.286. And the Z-score adds nothing
  *conditional* on conservation: among the 12 most conserved windows, 8 ribozyme
  and 4 not, ranking by Z gives AUC 0.625 from 32 pairs, chance within the noise.
  The second most conserved window, 701-780, is a ribozyme window whose Z is +0.08.
  So the expensive half of the pipeline is not earning its place as a detector.

**The reason to distrust it.** This is one contiguous conserved block in the middle
of the rod, and the ribozymes are in it. Conservation is pointing at a 280 nt
neighbourhood, 661-940, not at two 85 nt elements. On a genome whose conserved core
sat somewhere else it would point there instead. And GenBank Deltavirus is a poor
test: it is dominated by HDV genotype 1 at high identity, so the conservation
profile may be flat for reasons that have nothing to do with function.

**The practical consequence.** Generate candidates with conservation and nothing
else, and keep the MFE Z-score for confirming a short list, where it costs seconds
and is still the only statistic a rod cannot produce by itself. Do not scan a
genome with it.

**Where the window boundaries came from, and what was never tried.** A fixed grid,
for comparability of bit scores between windows; not the consensus paired blocks,
whose arms run from 7 to 189 nt. Conservation was not used to place them. The
combination of pairing and conservation that this experiment was supposed to test
therefore still has not been tested, and it is the obvious thing to build next:
grow a window out from a conservation peak while conservation holds up, and score
it with something that is not conservation. See
`doc/finding_ribozymes_de_novo_in_a_rod.md` for the exact rule and its cost.

## The next project: validate conservation on a diverse dataset

The question to answer: **does nucleotide conservation find ribozymes, or did it
find the conserved core of one over-sampled family?**

Sketch:

1. **Conservation is the candidate generator.** Rank windows by nucleotide
   conservation, take the top ones, and spend the folding and CM work only on
   those. The question below is whether that rank order survives outside one
   over-sampled family, not whether to use it.
2. **Diverse input.** Several families, not one cluster: other `msa_clusters`
   clusters, the ROD v1.1 VLE families with cmscan ribozyme annotations, and
   families with other ribozyme types (hammerhead, hairpin, twister, the 30 CMs in
   `data/small-2026-11-06.cm`) so the result is not about the HDV fold. Prefer
   alignments whose members are 60-80% identical, where neutral sites have actually
   had time to diverge.
3. **Same machinery.** Project onto a reference, slide a window, rank by
   conservation. `rod_window_cm_search.py --stages prepare` already writes
   conservation per window; the scan does not need the rest of that pipeline.
4. **The measurement.** Per family, where do the annotated ribozyme windows rank,
   and what does a fixed cutoff return? Pool into a precision/recall curve over
   families. The honest denominator is windows, not families.
5. **The controls that matter.**
   - CDS windows, to confirm the RNA-level preference above holds generally.
   - The rest of the conserved core: does conservation separate the ribozyme from
     the conserved region around it, or only the region from the rest of the genome?
     Score this explicitly, because on Deltavirus it is the open question.
   - Shuffled or family-permuted controls for the ranking itself.
6. **What would falsify it.** If the top windows by conservation are as often
   non-ribozyme conserved core as ribozyme, conservation is a region finder, and the
   job becomes a two stage one: conservation to pick the neighbourhood cheaply, then
   unwound MFE Z-score at several window lengths, and R-scape covariation on the
   unwound alignment, to pick the element inside it.

My expectation, to be checked rather than assumed: conservation will localize to a
functional neighbourhood reliably and resolve the element poorly, so a second stage
will still be needed to say where the ribozyme starts and ends and to throw out
conserved regions that are not ribozymes. On the Deltavirus evidence that second
stage should be R-scape covariation rather than the MFE Z-score, which earns its
AUC of 0.758 almost entirely on one window.
