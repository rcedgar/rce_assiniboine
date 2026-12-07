Write a Python script `py/gb2aa.py` that extracts amino acid sequences from nucleotide GenBank flat files (RNA virus records, GenBank and RefSeq). Use standard Python only.

## Inputs / outputs
- Input: one or more GenBank files (plain or `.gz`), or `-` for stdin. Multi-record files are common.
- Output: protein FASTA (`-o`, default stdout) plus a TSV report (`--report`) with one row per emitted sequence:
  `record_acc, feature_type, feature_index, protein_id, parent_protein_id, product, gene, location (string), strand, partial_5, partial_3, codon_start, transl_table, source_of_aa (given|translated|sliced), given_vs_translated (match|mismatch|na), flags (semicolon-separated), length_aa, mol_type, topology`
- FASTA header: `>{protein_id or record_acc|feat_type|idx} {product} [{record_acc}:{location}] flags=...`
- Log warnings to stderr; never crash on a bad record — skip and report it.
- Optional input: text file with GenBank accessions, output only translations for this subset (--accessions TEXTFILE).

## What to extract
1. **CDS features**
   - If `/translation` present: emit it (`source_of_aa=given`), but ALSO re-translate from the nucleotide location and record `match`/`mismatch` in the report (`--no-verify` to skip).
   - If absent (e.g. `/pseudo`, `/pseudogene`, or just missing): re-translate (`source_of_aa=translated`) unless `--skip-pseudo`; flag `pseudo`.
   - Re-translation must correctly handle:
     - compound locations: `join()`, `order()`, `complement()`, and overlapping/adjacent joins used for ribosomal frameshifts (e.g. `join(266..13468,13468..21555)`) — concatenate the parts in order (reverse-complementing minus-strand parts; `spliced_seq`), then translate;
     - `/codon_start` (1/2/3) — trim leading bases before translating;
     - `/transl_table` (default 1; honor e.g. 4 for mitoviruses);
     - `/transl_except=(pos:X..Y,aa:Zzz)` — possibly multiple, possibly on complement strand; map genomic positions to codon index within the spliced CDS and substitute (`aa:OTHER` → `X`, `aa:TERM` → `*`, `Sec`→`U`, `Pyl`→`O`);
     - partials (`<`, `>`) — don't require start/stop; trim incomplete trailing codon; flag `partial_5`/`partial_3`;
     - first codon: if 5′-complete, translate an alternative start as `M` (use `cds=False` translation then fix position 0 manually; don't use `cds=True` since it raises on many valid viral cases);
     - trailing stop: strip a single terminal `*`; internal stops → flag `internal_stop` (but not if explained by a transl_except);
     - flag `ribosomal_slippage`, `rna_editing`, and any `/exception` value verbatim; for `RNA editing` and other exceptions, expect mismatches and don't treat them as errors.
   - Ambiguous bases → `X`.
2. **mat_peptide / sig_peptide / proprotein / transit_peptide** (`--mature`, on by default):
   - If the feature has its own `/translation` (some RefSeq), use it.
   - Otherwise slice it out of the parent CDS's translation: find the CDS whose location contains the feature (same strand), map the feature's nucleotide start/end to codon positions within that CDS's spliced coordinates (respecting codon_start and joins — mat_peptides that span a frameshift junction must work, e.g. coronavirus nsp12), and slice the parent amino acid string. `source_of_aa=sliced`. Flag `no_parent` if none found; `frame_mismatch` if boundaries aren't codon-aligned.
   - Report the parent's protein_id in a `parent_protein_id` column.
3. **Annotated features only.** Do NOT infer ORFs from the nucleotide sequence. Records with no CDS or mature-peptide features (TSA/WGS/metagenomic contigs, records with only `source`, or coding regions annotated only as `gene`/`misc_feature`) produce no output; count them in the end-of-run summary (`records_without_proteins`).
4. Do NOT infer strand from `/mol_type`; just follow feature locations. Do record `mol_type` and topology in the report.

## Options
`--mature/--no-mature`, `--skip-pseudo`, `--no-verify`, `--only-cds`, `--report PATH`, `-o PATH`, `--jobs N` (optional multiprocessing per file), ``--accessions``.

## Code quality
- Single file, functions with type hints and docstrings, `argparse`, `logging`. Streaming over records (should handle ~millions of records without loading everything into memory).
- Put translation logic in pure functions (`spliced_seq`, `apply_transl_except`, `translate_cds`, `slice_mature`) so they can be unit-tested.

## Tests
Write `test_gb2aa.py` (pytest) using small hand-built records (`build_record`) covering: simple CDS; complement CDS; codon_start=2 partial; join with -1 frameshift overlap; transl_except readthrough (Gln) on both strands; transl_table=4 with UGA; pseudo CDS without translation; mat_peptide spanning a frameshift junction; records with no coding features (no features, circular, or only `gene`/`misc_feature`) produce no output even when the sequence contains a long open reading frame; given-vs-translated mismatch flagged under `/exception="RNA editing"`.

Run the tests and fix failures before finishing. Report the summary of what each test checks.
