# GenBank Deltavirus OQ863057.1 to OQ863060.1: CDS on the wrong strand

Found 2026-12-11 in `deltavirus/visualize_msa_and_gff.png`
(`bash/visualize_deltavirus_msa_and_gff.bash`), where the CDS of these four
genomes is in the opposite half of the alignment from all the others.

## Summary

The delta antigen (HDAg) CDS is annotated at 1-645 on the plus strand. In other
hepatitis delta virus genomes deposited in the genomic sense, it is on the minus
strand, usually at around 960-1610.

**The problem is in the sequences, not just the annotation.** The annotated CDS
is a real HDAg ORF, so changing its strand would not fix the records. Each
sequence appears to be a chimera of two different genomes:

- **1-645:** a large HDAg CDS in the coding (antigenomic) sense.
- **646-end:** genomic-sense sequence identical to the last 1048 or 1049 nt of an
  older genome from Iran. It includes both ribozymes and a second HDAg gene, on
  the minus strand, which is not annotated.

The CDS is where the first 633-635 nt of the older genome should be, so that
part of the genome is missing.

## Records

| Accession | Isolate | Length | Annotated CDS | Unannotated HDAg, minus strand |
|---|---|---|---|---|
| OQ863057.1 | AF01 | 1694 | 1-645 (+) | 969-1613 |
| OQ863058.1 | AF02 | 1693 | 1-645 (+) | 968-1612 |
| OQ863059.1 | AF03 | 1693 | 1-645 (+) | 967-1611 |
| OQ863060.1 | AF04 | 1694 | 1-645 (+) | 968-1612 |

All four are complete genomes from Afghanistan, collected in 2015 and submitted
on 22-APR-2023 in one study, "Complete genome analysis of Delta hepatitis from
Afghanistan" (unpublished, Sanger sequencing).

The minus-strand coordinates span the large HDAg (214 aa and stop codon). In
OQ863058.1 and OQ863059.1 there is a stop codon after 195 aa, i.e. they encode
the small HDAg. This is the normal amber stop codon which is removed by RNA
editing to make the large form.

## Evidence

**1. The annotated CDS is a real ORF.** 1-645 translates to a 214 aa large HDAg
on the plus strand.

**2. There is a second HDAg gene on the minus strand**, in the usual place. It is
not a copy of the first: the two are 79-92% identical (nt) in the same record.
Of the 860 genomes in `Deltavirus.fna`, only these four have HDAg motifs
(`PAKRAR` or `RGAPGGGF`) on both strands.

**3. The two parts match different genomes, on opposite strands.** Best matches
among the other 856 genomes:

| Accession | 1-645, minus-strand match | 646-end, plus-strand match (100%) |
|---|---|---|
| OQ863057.1 | OR613645.1, 99.0% over 1-589 (Guinea-Bissau) | KJ744245.1 635-1683 (Iran, D39-A) |
| OQ863058.1 | HQ005367.1, 100% (Turkey) | KJ744253.1 636-1683 (Iran, D60) |
| OQ863059.1 | MK890225.1, 99.8% (Pakistan) | KJ744230.1 635-1682 (Iran, D15) |
| OQ863060.1 | HQ005366.1, 99.2% (Turkey) | KJ744255.1 634-1682 (Iran, D66) |

The 646-end matches have no differences at all and run to the last letter of the
older record. That is not expected of independent isolates collected 8 to 12
years later in another country.

**4. The ribozymes are normal.** cmscan finds the genomic ribozyme at about
700-785 (+) and the antigenomic ribozyme at about 826-914 (-), as in other
genomes. So the 646-end part is in the usual genomic sense, and only 1-645 is
reversed.

## What is not known

The sequences do not show how this happened. One possibility is that only the
CDS was sequenced from these isolates and it was then joined to a published
genome, in the wrong orientation and at the wrong place. Only the submitter could
confirm this. The matches above are to the genomes in `Deltavirus.fna` only; all
of GenBank was not searched.

## Effect on our analysis

- **Alignment:** they are rows 211-214 of the cluster 1 MSA
  (`min_id60_rotated/cluster1.muscle3_iters2.afa`). Letters 1-645 are not
  homologous to the rest of their columns. The 646-end part is aligned correctly.
- **Identities:** they are only 75-76% identical to the cluster 1 centroid
  (PQ673679.1), which makes them look more diverged than they are.
- **Structure:** a fold of the full sequence does not represent a real genome.
- **CDS conservation graph:** not affected. Their annotated CDS is in columns
  where less than 10% of sequences have a CDS, which are not shown.

**Recommendation:** exclude these four records from alignments, trees and
structure analysis. Do not just move the CDS to the minus strand. They are still
in `Deltavirus.fna`, `Deltavirus.gff` and the clusters.

Other CDS on the plus strand in `Deltavirus.gff` (MK598004.2 to MK598012.2,
NC_076395.1 and NC_076410.1) are not the same problem: none of them has HDAg
motifs on both strands.
