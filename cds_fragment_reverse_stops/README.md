# Reverse-strand STOP-free frames in CDS fragments

**Question.** If a contig is really a fragment of a protein-coding gene that was
wrongly called circular, its sense frame has no STOP. How often does the
reverse strand *also* have a STOP-free frame? If it often does, the contig would
pass `py/rod_find_double_endless_orfs.py` as "double endless".

## Design
1. `download_cds.py 10000 data/cds_10k.fa 1`
   Searches GenBank nuccore for `bacteria[orgn] AND "complete cds"[title] AND 300:5000[slen]`
   (202,561 records), shuffles the IDs (seed 1), and fetches `fasta_cds_na`.
   Keeps one random valid CDS per record. A valid CDS has length %3 == 0, ends in a
   STOP, has no internal STOP, is ACGT only, and is not partial, pseudo or an exception.
   Duplicates are removed. Result: 10,000 CDSs from 12,000 records.
2. `fragment_experiment.py data/cds_10k.fa 100000 1 data/exp`
   Makes 100,000 fragments. Each one comes from a random CDS, has a random length
   L in {201, 204, ..., 300} and a random codon-aligned start, and excludes the
   terminal STOP. So frame 1 (the CDS frame) is STOP-free, which is asserted.
   The reverse complement is then tested in all 3 frames using code-1 STOPs:
   - *linear*: complete internal codons only.
   - *circular*: codons that wrap the origin are included, the same test as
     `rod_find_double_endless_orfs.py`.
   - Controls: (a) the fragment with its nucleotides shuffled; (b) an iid-base model
     using the fragment's own composition, where p(stop) = P(TTA)+P(CTA)+P(TCA) read
     on the sense strand.
3. `summarize.py data/exp_fragments.tsv > results.txt`

## Results (see results.txt)
| subset | n | reverse STOP-free (circular) | shuffled | iid model |
|---|---|---|---|---|
| **all** | 100,000 | **0.343** | 0.131 | 0.139 |
| GC < 0.3 | 4,258 | 0.057 | 0.008 | 0.010 |
| GC 0.3-0.4 | 21,036 | 0.060 | 0.018 | 0.023 |
| GC 0.4-0.5 | 25,952 | 0.117 | 0.041 | 0.048 |
| GC 0.5-0.6 | 25,388 | 0.433 | 0.122 | 0.134 |
| GC 0.6-0.7 | 19,276 | 0.777 | 0.309 | 0.320 |
| GC >= 0.7 | 4,090 | 0.925 | 0.634 | 0.623 |
| L 201-231 | 32,268 | 0.385 | 0.174 | 0.184 |
| L 234-264 | 32,355 | 0.340 | 0.130 | 0.137 |
| L 267-300 | 35,377 | 0.308 | 0.093 | 0.101 |

The 95% CI is about +/-0.003 overall. Linear and circular results differ by less than 0.002.

Which reverse frame is STOP-free: rc frame 0 0.285, rc frame 1 0.083, rc frame 2 0.033.

## Conclusions
- 34% of CDS fragments of 201-300 nt have a STOP-free reverse frame. For CDS
  fragments, "endless on both strands" is therefore a weak filter. Above 60% GC
  most fragments pass (78-93%).
- Real coding sequence is 2.5-7x more permissive than its composition predicts.
  The iid model and the shuffled control agree with each other, so the excess comes
  from coding structure and not from GC alone.
- The excess is almost all in rc frame 0, whose codons are the reverse complements
  of the sense codons. A STOP there requires sense codon TTA/CTA (Leu) or TCA (Ser).
  Those are rare codons, especially in GC-rich genomes, because of codon-usage bias.
- The source is GenBank single-gene "complete cds" submissions. This is a random
  sample of records, not of genomes, so it is weighted toward commonly sequenced genes
  and taxa.
