# Resolving reorf ORFs with a nucleotide MSA

Written 2026-12-11 from the Deltavirus work in `deltavirus/`.

Deltavirus is the warmup: the answer is known (one protein gene, the delta
antigen, with a known RNA editing site), so it calibrates the de novo tests before
they are used on metagenomic contigs where nothing is known. The answer is known
only up to GenBank being right, which it is not always; see the caveats at the
end.

`reorf -getorfs` reports every methionine-to-stop ORF, so most of what it finds is
noise: 702 Deltavirus genomes of about 1.7 kb give 5666 ORFs, 8 per genome, where
only one gene is known. This note is how to tell which of those ORFs are real, by
using a nucleotide MSA of the genomes to see which ORFs are in the same place in
many sequences.

The short version: **an ORF is defined by where it stops and by its reading frame.
Group on those two things, in alignment columns, and the real ORFs appear.**

## The pipeline

Run from `bash/`. Steps 1 and 2 are in `doc/cluster_and_rotate_for_msa.md`.

```bash
# 1. diverse clusters of circular sequences, rotated to a common start
./deltavirus_allvsall_pctid50.bash
./deltavirus_msa_clusters.bash
./deltavirus_msa_rotate.bash 60              # -> min_id60_rotated/clusterN.fa

# 2. align the rotated sequences (any nucleotide aligner; this is what was used
#    for cluster1.muscle3_iters2.afa)
muscle3 -in clusterN.fa -out clusterN.muscle3_iters2.afa -maxiters 2

# 3. ORFs of the SAME rotated FASTA
reorf -getorfs clusterN.fa -circular -mincodons 60 -output clusterN.reorf.faa

# 4. ORFs as GFF, then the figure
./deltavirus_reorf_gff.bash                  # both of the steps below
python3 ../py/reorf_faa_to_gff.py clusterN.reorf.faa clusterN.reorf.gff
~/miniconda3/envs/std/bin/python ../py/visualize_msa_and_gff.py \
	--msa clusterN.muscle3_iters2.afa --gff clusterN.reorf.gff \
	--orf-consensus-pct 25 --output orfs.png
```

`reorf_faa_to_gff.py` needs only core Python; `visualize_msa_and_gff.py` needs
numpy and pillow, so it is run from the conda env `std`.

**Run reorf on the rotated FASTA, the one that was aligned.** Then the ORF
coordinates are in the same frame of reference as the MSA rows and no `--rotate`
is needed. Running it on the original FASTA also works but every coordinate then
has to be rotated, and reverse-complemented for the minus-strand members.

`reorf_faa_to_gff.py` parses the reorf label
`<label> orfN codeC start-end/len(+frame)` and writes each ORF as a `CDS` feature,
so that anything that reads CDS features works on it. The terminal stop is not
part of the ORF. An ORF that crosses the origin of a circle (870 of the 5666 here)
becomes two lines with one ID, as GFF3 requires.

**Coordinates.** The figure projects the MSA onto one reference sequence, chosen
as the one with fewest gaps where most sequences have a letter, so one pixel is
one of its nucleotides and the x axis is position in it. Every position below is
therefore a position in that sequence, `PZ211834.1` for Deltavirus cluster 1, and
changing the reference renumbers everything.

## How ORFs are grouped

In `py/visualize_msa_and_gff.py`, with `--orf-consensus-pct`:

1. **By 3' end.** CDSs on the same strand whose 3' ends are within
   `--orf-end-tolerance` (2) columns are one ORF.
2. **Split by frame.** ORFs in the bucket that are not in the same frame are
   separated. Only same-frame ORFs are homologous.
3. **Merge.** ORFs that overlap, on the same strand and in the same frame, are the
   same ORF with a stop gained or lost in some sequences, and are merged. The name
   then says how many 3' ends it has. To bound the work, only ORFs found in a
   fifth of `--orf-consensus-pct` of sequences are considered here.
4. **Consensus.** An ORF found in at least `--orf-consensus-pct` of the sequences,
   after merging, is a consensus ORF. The rest are drawn in medium gray.

### Group on the stop, not the start

The stop is the sharp signal. Of the 702 Deltavirus sequences, 411 have their
delta antigen ORF stopping at exactly position 957 and 281 at position 1014, with
only 10 anywhere else. The start methionine is less reliable: 640 of the 692 start
at 1598 but the rest are spread over 141, 155 and further. Grouping on starts
would split one gene into several groups; grouping on stops does not.

### What "same frame" means in an MSA

The frame of an ORF is recorded as the position of each of its **columns** within
its codon (0, 1 or 2 in coding direction, `-1` where the ORF does not reach).
Two ORFs are in the same frame if these agree at `--orf-frame-pct` of the columns
they both cover, needing at least 30 shared columns (`MIN_SHARED_COLUMNS`).

This is a column-wise test, so it tolerates gaps, but **not indels between the two
sequences**: a 1 nt indel between them flips the phase of everything downstream of
it. That is why the threshold is 70% and not higher, and it is the main limitation
of the method.

## Checking a result

Do not trust the grouping without one of these.

**1. Are the proteins homologous? Use the representative members only.** Pull
each group's members out of the reorf FASTA by accession and ORF number, which is
what the GFF `ID` holds (`ACC_orfN`). This is
the decisive test, and the trap is that a group holds ORFs of very different
lengths that share a stop. Take members within a few amino acids of the group's
median length, and blastp one group against the other:

```bash
blastp -query groupA.faa -subject groupB.faa -outfmt "6 qseqid sseqid pident length evalue"
```

For the two Deltavirus plus-strand ORFs of 73 and 72 codons this gives no hit at
all (best 11 aa, E = 5.9), while within either group hits are 97% identity at
E = 2e-40. They are a frameshift apart, not homologs. Using the longest members
instead gives a misleading 71.8% over 117 aa, because those long ORFs belong to
other frames that share the same stop.

**2. Is the group internally frame-consistent?** Compare every member with the
group's commonest frame. The delta antigen groups give 96.5% and 98.9% mean
agreement; two groups that looked convincing in the figure gave 59.5% and 57.5%,
with no member above 90%, which means they were never one ORF: they are ORFs in
many frames that happen to stop in the same column.

**3. Does it agree with an independent annotation?** Here the GenBank CDS
features, mapped through `rotate.tsv` into MSA columns, land 3 columns short of
the reorf stop, as they should, because GenBank CDS includes the terminal stop
codon and reorf does not.

**Do not use column-wise amino acid identity between two groups.** For the pair
above it reports 72.3% identity where composition alone predicts 10.2%, which
looks like strong homology and is not: HDV is GC-rich and the proteins are full of
G, P, R and S runs, so a frameshifted reading still gives similar residues.

## Deltavirus result

`bash/deltavirus_reorf_gff.bash` -> `deltavirus/visualize_msa_and_reorf.png`,
from 5666 ORFs in 702 sequences, at the defaults (25% consensus, 70% frame):

| Consensus ORF | Sequences | Note |
|---|---|---|
| `- 1598-957, 213 codons, 2 stops` | 99% | delta antigen, both editing forms |
| `+ 1087-1293, 72 codons, 2 stops` | 60% | |
| `+ 1438-1641, 68 codons, 6 stops` | 51% | |
| `+ 995-1207, 73 codons, 3 stops` | 47% | not homologous to `+ 1087-1293` |
| `+ 891-1517, 209 codons, 2 stops` | 27% | |

The only ORF with a known function is the first. The large and small delta
antigens stop at 957 and 1014, agree in frame at 100% of 585 well covered
columns, and merge into one ORF covering 692 of the 702 sequences: this
is the UAG -> UGG editing site, recovered without being told about it.

The plus-strand ORFs are unannotated, and the next section argues they are
artifacts of the delta antigen gene on the other strand.

## Choosing `--orf-frame-pct`

| Value | Deltavirus result |
|---|---|
| 50 | 6 ORFs; over-merges, one group reaches 10 stops and 79% |
| **70** | 5 ORFs, as above |
| 90 | 4 ORFs; the delta antigen group loses members, 99% -> 92% |

Too low and unrelated frames chain together through overlaps; too high and indels
near the ends of ORFs split real groups. One pair that the default splits is
genuinely homologous: two of its members are 92.9% identical over 127 aa and agree
in frame over 350 of 457 columns, disagreeing only in the last 100, where the
alignment has an indel. Improving the alignment in such regions would help more
than tuning this number.

## Is a consensus ORF a gene? De novo tests

**No. A conserved ORF says the nucleotides are conserved, and conservation has no
direction**: it does not say which strand or which frame the constraint acts on.
Everything below can be computed from contigs alone, with no annotation.

### The shadow ORF problem

Every plus-strand consensus ORF above lies inside the delta antigen gene
(957-1598), read the other way: 100% for `+ 995-1207` and `+ 1087-1293`, 89% for
`+ 891-1517`, 79% for `+ 1438-1641`. Purifying selection on the delta antigen protein fixes most of the
nucleotides, and the reverse complement inherits that conservation for free,
including the absence of stops, because which antisense stops appear is a function
of the sense strand's codon usage. A long conserved antisense ORF is the expected
by-product of a real gene, not a second gene.

Other constraints that conserve nucleotides without anyone translating them:

- **RNA secondary structure.** These genomes are rods with most bases paired, and
  selection to keep a helix constrains both partners of every pair.
- **Other RNA elements**: ribozymes, the editing-site hairpin, replication and
  promoter signals.
- **Base composition.** All three stop codons are AT-rich, so a GC-rich contig
  keeps frames open by itself. These genomes are 59.4% GC, giving P(stop) = 0.031
  per random codon, one stop per 32 codons, and 15% of random frames running 60
  codons or more. A crude expectation is about 16 ORFs of 60+ codons per genome
  over six frames; reorf found 8.1, and it needs a methionine start, which
  accounts for part of the gap. **Long ORFs here are not surprising at all.**
- **Phylogenetic non-independence.** "Present in 47% of sequences" is not 330
  independent observations: an ORF that arose once in an ancestor is inherited by
  a whole clade. The consensus percentage counts sequences, not evolutionary
  events, so it is an upper bound on the evidence.

### Diagnostics, calibrated on the known answer

`null%` is the percentage of random frames of that genome composition that would
run that long without a stop, `(1 - P(stop))^codons`, and `enrichment` is the
observed intactness over that null.

| ORF | codons | intact | stops | null | enrichment | in paired blocks |
|---|---|---|---|---|---|---|
| `- 1598-957` delta antigen | 213 | 99% | 2 | 0.1% | 864x | 89% |
| `+ 891-1517` | 209 | 27% | 2 | 0.1% | 208x | 84% |
| `+ 1087-1293` | 72 | 60% | 2 | 10.1% | 6x | 80% |
| `+ 1438-1641` | 68 | 51% | 6 | 11.5% | 4x | 97% |
| `+ 995-1207` | 73 | 47% | 3 | 9.8% | 5x | 82% |

What each column is worth, now that the right answer is visible:

- **Intactness is the strongest single signal.** The real gene is intact in 99% of
  sequences; everything else is broken in 40-70% of them. A gene that a virus
  needs does not tolerate a stop codon.
- **Stop drift** says the same thing from the other side. The real gene has two 3'
  ends and both are meaningful (the editing site). Six ends means the boundary is
  wandering.
- **Length against the composition null** separates long ORFs from short ones but
  **does not separate a gene from its shadow**: the 209-codon antisense shadow
  scores 208x, within reach of the real gene's 864x. Never use it alone.
- **Opposite-strand overlap** is the test that catches shadows. Treat two
  overlapping ORFs on opposite strands as competing hypotheses and keep the one
  with higher intactness and less stop drift; the loser is a candidate shadow.
- **Overlap with consensus paired blocks** (`--rnafold`) is uninformative in this
  family: the rod pairs everything, so all five score 80-97%. It may discriminate
  in a family whose structure is local.

### What would settle it

- **dN/dS designed for overlapping genes**, such as OLGenie. Ordinary dN/dS is
  invalid here because a synonymous site in one frame is nonsynonymous in the
  other. The sharp question: among substitutions that are synonymous for the
  winning ORF, do they avoid changing the candidate's amino acid?
- **A protein homology hit** (hmmsearch against Pfam, blastp against nr). A hit
  settles it; absence of a hit is exactly when the statistics above matter.
- **Independent occurrence** in a distant lineage: the same ORF, in the same place
  and frame, in another family is hard to explain as a shadow.
- **Direct evidence**: ribosome profiling, mass spectrometry, antibody. No genome
  alignment substitutes for these.

## Applying this to metagenomic contigs

The pipeline needs no annotation, so it transfers as it is. Per family or cluster:

1. Cluster, rotate and align, then reorf and `reorf_faa_to_gff.py`, as above. Keep
   clusters tight enough that one MSA is meaningful; `--min_id 60` worked here.
2. **Compute the composition null from those contigs**, not from this note. P(stop)
   of 0.031 is a property of a 59% GC genome; an AT-rich family will have far
   shorter chance ORFs and a 70-codon ORF may then be real evidence.
3. Rank candidates by intactness first, then stop drift, then enrichment.
4. **Resolve strand competition before believing anything**: list the overlaps on
   the opposite strand and keep the better-supported ORF of each pair.
5. **Discount for phylogeny.** Use the de-redundant member sets that
   `msa_diverse_clusters.py` produces (nothing above `--max_id`, 97%), and read a
   high percentage as "inherited by this clade" until stop gain and loss events
   are counted on a tree.
6. Only then search for protein homology, and report the survivors as candidate
   ORFs, not genes.

A reasonable first filter for a novel family, from the calibration above: intact
in more than 90% of sequences, at most two or three 3' ends, enrichment of a
hundredfold or more, and no better-supported ORF on the opposite strand. In
Deltavirus that keeps exactly one ORF, the right one.

## Caveats of the warmup

The known answer is the GenBank annotation, which is wrong in places, so a
mismatch is not automatically the method's fault:

- Four records are chimeras with the delta antigen annotated on the wrong strand;
  see `doc/genbank_misannotated_DV_wrong_strand.md`.
- RNA editing makes the annotation disagree with the literal sequence: 144 CDSs
  annotated as the large antigen sit in genomes whose unedited stop is still
  present, so reorf stops early and is right to; 33 annotated as the small antigen
  read through. Only 45 of those 144 declare `transl_except`.

## Known limitations

- **Indel-rich regions shatter groups.** The frame test is alignment-relative, so
  where the MSA is unreliable a real ORF family breaks into pieces that each fall
  below the consensus threshold and disappear into gray. This is what happens on
  the left half of the Deltavirus figure.
- **Merging can chain.** A overlaps B and B overlaps C merges all three even if A
  and C do not overlap. Watch the stop count in the name: many stops means the
  group deserves a look.
- **A consensus ORF is not a gene**, as above: it only says the ORF is in the same
  place, in the same frame, in many sequences.
