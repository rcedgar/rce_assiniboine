# Resolving reorf ORFs with a nucleotide MSA

Written 2026-12-11 from the Deltavirus work in `deltavirus/`.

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
delta antigen ORF stopping at exactly column 1009 and 281 at column 1067, with
only 10 anywhere else. The start methionine varies much more: the same group has
starts spread over at least 1652, 159, 174 and 1. Grouping on starts would split
one gene into many groups; grouping on stops does not.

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
| `- 1653-1010, 213 codons, 2 stops` | 99% | delta antigen, both editing forms |
| `+ 1141-1347, 72 codons` | 60% | |
| `+ 1492-1697, 68 codons, 7 stops` | 51% | |
| `+ 1048-1261, 73 codons, 3 stops` | 47% | not homologous to `+ 1141-1347` |
| `+ 943-1571, 209 codons, 2 stops` | 27% | |

The only ORF with a known function is the first. The large and small delta
antigens stop at columns 1009 and 1067, agree in frame at 100% of 585 well
covered columns, and merge into one ORF covering 692 of the 702 sequences: this
is the UAG -> UGG editing site, recovered without being told about it.

The plus-strand ORFs are unannotated. Being conserved in position and frame in
half the genomes is suggestive but is not evidence of translation; in a GC-rich
genome long ORFs are common by chance, and the minus strand of a conserved gene
carries ORFs of its own.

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

## Known limitations

- **Indel-rich regions shatter groups.** The frame test is alignment-relative, so
  where the MSA is unreliable a real ORF family breaks into pieces that each fall
  below the consensus threshold and disappear into gray. This is what happens on
  the left half of the Deltavirus figure.
- **Merging can chain.** A overlaps B and B overlaps C merges all three even if A
  and C do not overlap. Watch the stop count in the name: many stops means the
  group deserves a look.
- **A consensus ORF is not a gene.** It only says the ORF is in the same place, in
  the same frame, in many sequences. Codon-level evidence (dN/dS) or a protein
  database search is what would settle it.
