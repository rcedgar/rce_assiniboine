"""pytest tests for gb2aa.py (run: python3 -m pytest py/test_gb2aa.py)."""

import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import gb2aa  # noqa: E402
from gb2aa import (Options, build_record, parse_location,  # noqa: E402
                   process_record, revcomp, slice_mature, translate_cds)

CDS_MKFG = "ATGAAATTTGGGTAA"


def emit(rec, **kw):
    return list(process_record(rec, Options(**kw)))


def only(items, ftype="CDS"):
    sel = [e for e in items if e.feature_type == ftype]
    assert len(sel) == 1, sel
    return sel[0]


# --- location parsing -------------------------------------------------------

def test_parse_location_forms():
    loc = parse_location("complement(join(<10..20, 30..>40))")
    assert [(p.start, p.end, p.strand) for p in loc.parts] == [(29, 40, -1), (9, 20, -1)]
    assert loc.partial_5 and loc.partial_3
    loc = parse_location("join(complement(30..40),complement(10..20))")
    assert [(p.start, p.end, p.strand) for p in loc.parts] == [(29, 40, -1), (9, 20, -1)]
    assert parse_location("order(1..3,7..9)").operator == "order"
    assert parse_location("AB000001.1:5..9").is_remote
    assert len(parse_location("5^6")) == 0
    assert len(parse_location("7")) == 1


# --- CDS translation ----------------------------------------------------------

def test_simple_cds():
    """Plain CDS with /translation: given emitted, re-translation matches."""
    seq = "GG" + CDS_MKFG + "CC"
    rec = build_record(seq, [("CDS", "3..17", {"translation": "MKFG", "protein_id": "P1.1",
                                               "product": "test protein"})])
    e = only(emit(rec))
    assert e.aa == "MKFG" and e.source_of_aa == "given" and e.given_vs_translated == "match"
    assert e.strand == 1 and e.flags == []
    assert e.fasta().startswith(">P1.1 test protein [TEST1.1:3..17]")


def test_complement_cds():
    """CDS on the minus strand is reverse-complemented before translation."""
    seq = "GG" + revcomp(CDS_MKFG) + "CC"
    rec = build_record(seq, [("CDS", "complement(3..17)", {})])
    e = only(emit(rec))
    assert e.aa == "MKFG" and e.source_of_aa == "translated" and e.strand == -1
    assert "no_given_translation" in e.flags
    assert e.seq_id == "TEST1.1|CDS|1"


def test_codon_start_2_partial():
    """codon_start=2 on a 5'/3'-partial CDS: one base trimmed, TTG not -> M,
    trailing incomplete codon dropped."""
    seq = "C" + "TTGAAACCC" + "G"
    rec = build_record(seq, [("CDS", "<1..>11", {"codon_start": "2"})])
    e = only(emit(rec))
    assert e.aa == "LKP"
    assert e.partial_5 and e.partial_3
    assert "no_stop" not in e.flags and "incomplete_codon" not in e.flags


def test_alternative_start_complete():
    """5'-complete CDS starting with TTG (a start in table 1) gives M."""
    aa, flags = translate_cds("TTGAAACCCTAA")
    assert aa == "MKP" and flags == []


def test_join_minus1_frameshift_overlap():
    """join(1..9,9..20): base 9 read twice (-1 ribosomal frameshift)."""
    seq = "ATGAAAGCC" + "TAAGGGCCTGA"
    rec = build_record(seq, [("CDS", "join(1..9,9..20)",
                              {"ribosomal_slippage": None, "translation": "MKALRA"})])
    e = only(emit(rec))
    assert e.given_vs_translated == "match"
    assert "ribosomal_slippage" in e.flags
    # unshifted reading would stop after MKA
    assert translate_cds(seq[:12])[0] == "MKA"


def test_transl_except_plus_strand():
    """Readthrough of an internal TAG as Gln on the plus strand."""
    seq = "ATGAAATAGCCCTAA"
    rec = build_record(seq, [("CDS", "1..15", {"transl_except": "(pos:7..9,aa:Gln)"})])
    e = only(emit(rec))
    assert e.aa == "MKQP" and "internal_stop" not in e.flags
    rec = build_record(seq, [("CDS", "1..15", {})])
    e = only(emit(rec))
    assert e.aa == "MK*P" and "internal_stop" in e.flags


def test_transl_except_minus_strand():
    """Readthrough as Gln on the minus strand (complement transl_except)."""
    seq = "GGGG" + revcomp("ATGAAATAGCCCTAA")
    # TAG is at 7..9 of the CDS; on the genome it is complement(11..13)
    rec = build_record(seq, [("CDS", "complement(5..19)",
                              {"transl_except": "(pos:complement(11..13),aa:Gln)"})])
    e = only(emit(rec))
    assert e.aa == "MKQP" and "internal_stop" not in e.flags


def test_transl_except_completes_stop():
    """Incomplete terminal TA completed to TAA by transl_except aa:TERM."""
    rec = build_record("ATGAAATA", [("CDS", "1..8", {"transl_except": "(pos:7..8,aa:TERM)"})])
    e = only(emit(rec))
    assert e.aa == "MK" and e.flags == ["no_given_translation"]


def test_transl_table_4_uga():
    """UGA = Trp in table 4 (mitoviruses), stop in table 1."""
    seq = "ATGTGAAAATAA"
    e = only(emit(build_record(seq, [("CDS", "1..12", {"transl_table": "4"})])))
    assert e.aa == "MWK" and e.transl_table == 4 and "internal_stop" not in e.flags
    e = only(emit(build_record(seq, [("CDS", "1..12", {})])))
    assert e.aa == "M*K" and "internal_stop" in e.flags


def test_pseudo_cds():
    """Pseudo CDS without /translation is re-translated and flagged;
    --skip-pseudo drops it."""
    rec = build_record(CDS_MKFG, [("CDS", "1..15", {"pseudo": None})])
    e = only(emit(rec))
    assert e.aa == "MKFG" and e.source_of_aa == "translated" and "pseudo" in e.flags
    assert emit(rec, skip_pseudo=True) == []


def test_ambiguous_bases():
    """Ambiguous codons: resolved if all expansions agree, else X."""
    assert translate_cds("ATGGCNTAA")[0] == "MA"
    assert translate_cds("ATGNNNTAA")[0] == "MX"
    assert translate_cds("ATGAARTAA")[0] == "MK"


def test_rna_editing_mismatch():
    """Given translation differs (RNA editing): given emitted, mismatch
    reported, exception copied to flags."""
    seq = "ATGAAACTTGGGTAA"  # translates MKLG
    rec = build_record(seq, [("CDS", "1..15", {"translation": "MKFG",
                                               "exception": "RNA editing"})])
    e = only(emit(rec))
    assert e.aa == "MKFG" and e.given_vs_translated == "mismatch"
    assert "rna_editing" in e.flags and "exception=RNA editing" in e.flags


# --- mature peptides ------------------------------------------------------------

def test_mat_peptide_across_frameshift():
    """mat_peptide spanning the -1 frameshift junction is sliced correctly
    from the frameshifted parent; parent protein_id reported."""
    seq = "ATGAAAGCC" + "TAAGGGCCTGA"
    rec = build_record(seq, [
        ("CDS", "join(1..9,9..20)", {"protein_id": "PP1AB.1", "ribosomal_slippage": None}),
        ("CDS", "1..12", {"protein_id": "PP1A.1"}),
        ("mat_peptide", "1..6", {"product": "nsp1"}),
        ("mat_peptide", "join(7..9,9..17)", {"product": "nsp12-like"}),
        ("mat_peptide", "2..7", {"product": "offframe"}),
    ])
    items = emit(rec)
    cds = [e for e in items if e.feature_type == "CDS"]
    assert [c.aa for c in cds] == ["MKALRA", "MKA"]
    mats = {e.product: e for e in items if e.feature_type == "mat_peptide"}
    assert mats["nsp1"].aa == "MK" and mats["nsp1"].source_of_aa == "sliced"
    assert mats["nsp12-like"].aa == "ALRA"
    assert mats["nsp12-like"].parent_protein_id == "PP1AB.1"
    assert "frame_mismatch" in mats["offframe"].flags


def test_mat_peptide_minus_and_no_parent():
    """Slicing on the minus strand; a mat_peptide outside any CDS is skipped."""
    seq = "GG" + revcomp(CDS_MKFG) + "CC"
    rec = build_record(seq, [("CDS", "complement(3..17)", {"protein_id": "P.1"}),
                             ("mat_peptide", "complement(9..14)", {}),
                             ("mat_peptide", "1..2", {})])
    mats = [e for e in emit(rec) if e.feature_type == "mat_peptide"]
    assert len(mats) == 1 and mats[0].aa == "KF"


def test_slice_mature_pure():
    loc = parse_location("1..15")
    pep, flags = slice_mature(loc, "MKFG", parse_location("4..12"))
    assert pep == "KFG" and flags == []


# --- annotated features only --------------------------------------------------

CIRC = "CCCAAAGGG" + "TAA" + "GGGTTTCCCAAA"  # 24 nt


def test_no_orf_inference():
    """Only annotated coding features are reported: records with no CDS (or
    only gene/misc_feature annotations) give nothing, linear or circular,
    even when the sequence contains a long open reading frame."""
    orf_nt = "ATG" + "AAA" * 200 + "TAA"
    assert emit(build_record(orf_nt)) == []
    assert emit(build_record(orf_nt, topology="circular")) == []
    rec = build_record(orf_nt, [("source", f"1..{len(orf_nt)}", {"mol_type": "genomic RNA"}),
                                ("gene", f"1..{len(orf_nt)}", {"gene": "x"}),
                                ("misc_feature", "4..90", {"note": "putative ORF"})])
    assert emit(rec) == []
    # a CDS in the same record is reported, and only it
    rec.features.append(gb2aa.Feature("CDS", f"1..{len(orf_nt)}", {}))
    items = emit(rec)
    assert [e.feature_type for e in items] == ["CDS"] and items[0].aa == "M" + "K" * 200


# --- parsing and CLI ----------------------------------------------------------------

GB_TEXT = """LOCUS       AB000001                  24 bp    RNA     linear   VRL 01-JAN-2020
DEFINITION  Test virus.
ACCESSION   AB000001
VERSION     AB000001.1
FEATURES             Location/Qualifiers
     source          1..24
                     /organism="Test virus"
                     /mol_type="genomic RNA"
     CDS             join(1..9,
                     9..20)
                     /ribosomal_slippage
                     /product="poly
                     protein"
                     /protein_id="XX000001.1"
                     /translation="MKA
                     LRA"
ORIGIN
        1 atgaaagcct aagggcctga aaaa
//
LOCUS       AB000002                  24 bp    RNA     circular VRL 01-JAN-2020
ACCESSION   AB000002
VERSION     AB000002.2
FEATURES             Location/Qualifiers
     source          1..24
                     /mol_type="genomic RNA"
ORIGIN
        1 cccaaaggg taagggtttc ccaaa
//
"""


def test_parse_genbank_text():
    recs = list(gb2aa.iter_records(GB_TEXT.splitlines(True)))
    assert [r.acc for r in recs] == ["AB000001.1", "AB000002.2"]
    r = recs[0]
    cds = r.features[1]
    assert cds.location_text == "join(1..9,9..20)"
    assert cds.q("product") == "poly protein"
    assert cds.q("translation") == "MKALRA"
    assert r.mol_type == "genomic RNA" and recs[1].topology == "circular"
    assert recs[1].seq == CIRC.lower()


def test_cli_gz_report_and_accessions(tmp_path):
    gb = tmp_path / "in.gb.gz"
    with gzip.open(gb, "wt") as fh:
        fh.write(GB_TEXT)
    out, rep = tmp_path / "out.faa", tmp_path / "rep.tsv"
    rc = gb2aa.main([str(gb), "-o", str(out), "--report", str(rep)])
    assert rc == 0
    rows = [l.rstrip("\n").split("\t") for l in open(rep)]
    hdr = rows[0]
    assert hdr == gb2aa.REPORT_COLUMNS
    d = [dict(zip(hdr, r)) for r in rows[1:]]
    assert d[0]["protein_id"] == "XX000001.1" and d[0]["given_vs_translated"] == "match"
    assert d[0]["mol_type"] == "genomic RNA"
    # AB000002.2 (circular, no CDS) contributes nothing
    assert [x["record_acc"] for x in d] == ["AB000001.1"]
    fa = open(out).read()
    assert ">XX000001.1 poly protein [AB000001.1:join(1..9,9..20)]" in fa

    acc = tmp_path / "acc.txt"
    acc.write_text("AB000002\n")
    gb2aa.main([str(gb), "-o", str(out), "--report", str(rep), "--accessions", str(acc)])
    assert len(list(open(rep))) == 1  # header only: AB000002 has no CDS
    acc.write_text("AB000001.1\nAB000002\n")
    gb2aa.main([str(gb), "-o", str(out), "--report", str(rep), "--accessions", str(acc)])
    accs = {l.split("\t")[0] for l in list(open(rep))[1:]}
    assert accs == {"AB000001.1"}


def test_cli_jobs(tmp_path):
    paths = []
    for i in range(3):
        p = tmp_path / f"in{i}.gb"
        p.write_text(GB_TEXT)
        paths.append(str(p))
    out1, out2 = tmp_path / "a.faa", tmp_path / "b.faa"
    gb2aa.main(paths + ["-o", str(out1)])
    gb2aa.main(paths + ["-o", str(out2), "--jobs", "3"])
    assert open(out1).read() == open(out2).read()


def test_bad_record_does_not_crash():
    bad = GB_TEXT.replace("join(1..9,\n                     9..20)", "join(1..9,,garbage")
    items = []
    for r in gb2aa.iter_records(bad.splitlines(True)):
        items += list(process_record(r, Options()))
    # CDS has a given translation, so it is still emitted, flagged untranslatable
    cds = only(items)
    assert cds.aa == "MKALRA" and "untranslatable" in cds.flags


def test_ambiguity_letters_and_ambiguous_start():
    """NCBI conventions: RAY -> B, SAR -> Z, MTT -> J; MTG (ATG/CTG) is a
    start codon in table 1 so a 5'-complete CDS starting MTG gives M."""
    assert translate_cds("ATGRAYSARMTTTAA")[0] == "MBZJ"
    tr = gb2aa.get_translator(1)
    tr.aa("MTG")  # caching must not break is_start
    assert tr.is_start("MTG")
    assert translate_cds("MTGAAATAA")[0] == "MK"
