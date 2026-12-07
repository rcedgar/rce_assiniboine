#!/usr/bin/env python3
"""gb2aa.py -- extract amino acid sequences from nucleotide GenBank flat files.

Designed for RNA virus records (GenBank and RefSeq), but works on any
nucleotide GenBank file. Standard library only (no Biopython).

What is emitted
---------------
* CDS features. The given /translation is emitted when present and, unless
  --no-verify, is compared with a re-translation of the nucleotide location.
  CDS without /translation (pseudo, or simply missing) are re-translated.
  Re-translation handles join/order/complement, ribosomal-frameshift joins
  with overlapping parts, /codon_start, /transl_table, /transl_except,
  5'/3' partials, alternative start codons and ambiguous bases.
* mat_peptide / sig_peptide / proprotein / transit_peptide / propeptide
  (--mature, on by default): the feature's own /translation if present,
  otherwise sliced from the translation of the parent CDS.

Only annotated protein-coding features are reported; no ORFs are inferred
from the nucleotide sequence, so records without such features give nothing.

Outputs: protein FASTA (-o, default stdout) and an optional TSV report
(--report) with one row per emitted sequence. Warnings go to stderr. A bad
record or feature is skipped and reported; it never stops the run.

Example
-------
    python3 py/gb2aa.py viruses.gb.gz -o viruses.faa --report viruses.tsv
"""

from __future__ import annotations

import argparse
import gzip
import logging
import multiprocessing
import os
import re
import shutil
import sys
import tempfile
from dataclasses import dataclass, field
from typing import Callable, Iterable, Iterator, Optional, TextIO

log = logging.getLogger("gb2aa")

# ---------------------------------------------------------------------------
# Genetic codes
# ---------------------------------------------------------------------------

# NCBI genetic codes. Codon order is NCBI's: base1, base2, base3 each over
# "TCAG". First string = amino acids, second = start codons ('M').
CODON_TABLES: dict[int, tuple[str, str]] = {
    1: ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "---M---------------M---------------M----------------------------"),
    2: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        "--------------------------------MMMM---------------M------------"),
    3: ("FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "----------------------------------MM---------------M------------"),
    4: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "--MM---------------M------------MMMM---------------M------------"),
    5: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
        "---M----------------------------MMMM---------------M------------"),
    6: ("FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "-----------------------------------M----------------------------"),
    9: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        "-----------------------------------M---------------M------------"),
    10: ("FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "-----------------------------------M----------------------------"),
    11: ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "---M---------------M------------MMMM---------------M------------"),
    12: ("FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "-------------------M---------------M----------------------------"),
    13: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
         "---M------------------------------MM---------------M------------"),
    14: ("FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
         "-----------------------------------M----------------------------"),
    15: ("FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "-----------------------------------M----------------------------"),
    16: ("FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "-----------------------------------M----------------------------"),
    21: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
         "-----------------------------------M---------------M------------"),
    22: ("FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "-----------------------------------M----------------------------"),
    23: ("FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "--------------------------------M--M---------------M------------"),
    24: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
         "---M---------------M---------------M---------------M------------"),
    25: ("FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "---M-------------------------------M---------------M------------"),
    26: ("FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "-------------------M---------------M----------------------------"),
    27: ("FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "-----------------------------------M----------------------------"),
    28: ("FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "-----------------------------------M----------------------------"),
    29: ("FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "-----------------------------------M----------------------------"),
    30: ("FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "-----------------------------------M----------------------------"),
    31: ("FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "-----------------------------------M----------------------------"),
    32: ("FFLLSSSSYY*WCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "---M---------------M------------MMMM---------------M------------"),
    33: ("FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
         "---M---------------M---------------M---------------M------------"),
}

IUPAC: dict[str, str] = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}

_COMP = str.maketrans("ACGTUMRWSYKVHDBNacgtumrwsykvhdbn",
                      "TGCAAKYWSRMBDHVNtgcaakywsrmbdhvn")

AA3_TO_1: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O", "TERM": "*", "OTHER": "X",
    "ASX": "B", "GLX": "Z", "XLE": "J", "XAA": "X", "STOP": "*",
}

# Ambiguous codons resolving to exactly these pairs get the IUPAC ambiguity
# letter, as NCBI does (e.g. RAY -> B, SAR -> Z, MTT -> J).
_AMBIG_AA: dict[frozenset, str] = {
    frozenset("DN"): "B", frozenset("EQ"): "Z", frozenset("IL"): "J",
}

MATURE_TYPES = ("mat_peptide", "sig_peptide", "proprotein",
                "transit_peptide", "propeptide")


def revcomp(s: str) -> str:
    """Reverse complement of a nucleotide string (IUPAC aware)."""
    return s.translate(_COMP)[::-1]


class Translator:
    """Codon -> amino acid lookup for one NCBI genetic code.

    Codons with IUPAC ambiguity codes are expanded; if every expansion gives
    the same amino acid it is used, D/N -> B, E/Q -> Z, I/L -> J, otherwise
    'X'. Unknown characters -> 'X'.
    """

    def __init__(self, table_id: int) -> None:
        if table_id not in CODON_TABLES:
            raise KeyError(f"unknown genetic code {table_id}")
        self.table_id = table_id
        aas, starts = CODON_TABLES[table_id]
        b = "TCAG"
        self.codons: dict[str, str] = {}
        self.starts: set[str] = set()
        self._cache: dict[str, str] = {}  # non-ACGT / lowercase codons
        i = 0
        for b1 in b:
            for b2 in b:
                for b3 in b:
                    self.codons[b1 + b2 + b3] = aas[i]
                    if starts[i] == "M":
                        self.starts.add(b1 + b2 + b3)
                    i += 1

    def aa(self, codon: str) -> str:
        """Translate one codon (any case, U or T)."""
        r = self.codons.get(codon)
        if r is not None:
            return r
        r = self._cache.get(codon)
        if r is not None:
            return r
        c = codon.upper().replace("U", "T")
        r = self.codons.get(c)
        if r is None:
            r = self._ambiguous(c)
        if len(self._cache) < 100000:
            self._cache[codon] = r
        return r

    def _ambiguous(self, c: str) -> str:
        if len(c) != 3:
            return "X"
        try:
            e = [IUPAC[x] for x in c]
        except KeyError:
            return "X"
        found = {self.codons[x + y + z] for x in e[0] for y in e[1] for z in e[2]}
        if len(found) == 1:
            return found.pop()
        return _AMBIG_AA.get(frozenset(found), "X")

    def is_start(self, codon: str) -> bool:
        """True if codon is a start codon in this code (an ambiguous codon
        counts if every expansion is a start, e.g. MTG in table 1)."""
        c = codon.upper().replace("U", "T")
        if c in self.starts:
            return True
        if len(c) != 3 or c in self.codons:
            return False
        try:
            e = [IUPAC[x] for x in c]
        except KeyError:
            return False
        return all(x + y + z in self.starts for x in e[0] for y in e[1] for z in e[2])

    def translate(self, nt: str) -> str:
        """Translate all complete codons of nt (frame 0), no special cases."""
        aa = self.aa
        return "".join(aa(nt[i:i + 3]) for i in range(0, len(nt) - 2, 3))


_TRANSLATORS: dict[int, Translator] = {}


def get_translator(table_id: int) -> Translator:
    """Cached Translator for an NCBI table id (KeyError if unknown)."""
    t = _TRANSLATORS.get(table_id)
    if t is None:
        t = Translator(table_id)
        _TRANSLATORS[table_id] = t
    return t


# ---------------------------------------------------------------------------
# Locations
# ---------------------------------------------------------------------------

class LocationError(ValueError):
    """Location cannot be parsed or cannot be used on this record."""


@dataclass
class Part:
    """One contiguous interval. 0-based half-open [start, end)."""
    start: int
    end: int
    strand: int = 1            # +1 or -1
    fuzzy_start: bool = False  # '<' on the lower coordinate
    fuzzy_end: bool = False    # '>' on the upper coordinate
    remote: Optional[str] = None  # accession of another record

    def __len__(self) -> int:
        return self.end - self.start


@dataclass
class Location:
    """Feature location: parts listed in transcription (5'->3') order."""
    parts: list[Part]
    operator: str = ""   # "join", "order" or ""
    text: str = ""

    @property
    def strand(self) -> int:
        """+1, -1, or 0 if mixed."""
        s = {p.strand for p in self.parts}
        return s.pop() if len(s) == 1 else 0

    @property
    def partial_5(self) -> bool:
        p = self.parts[0]
        return p.fuzzy_start if p.strand == 1 else p.fuzzy_end

    @property
    def partial_3(self) -> bool:
        p = self.parts[-1]
        return p.fuzzy_end if p.strand == 1 else p.fuzzy_start

    @property
    def is_remote(self) -> bool:
        return any(p.remote for p in self.parts)

    def five_prime_pos(self) -> int:
        """0-based genomic coordinate of the first transcribed base."""
        p = self.parts[0]
        return p.start if p.strand == 1 else p.end - 1

    def three_prime_pos(self) -> int:
        """0-based genomic coordinate of the last transcribed base."""
        p = self.parts[-1]
        return p.end - 1 if p.strand == 1 else p.start

    def __len__(self) -> int:
        return sum(len(p) for p in self.parts)


_POS_RE = re.compile(r"([<>]?)(\d+)")
_ONEOF_RE = re.compile(r"\((\d+)\.(\d+)\)")
_ACC_RE = re.compile(r"([A-Za-z][A-Za-z0-9_]*(?:\.\d+)?):")


class _LocParser:
    """Recursive-descent parser for INSDC location strings."""

    KEYWORDS = ("complement", "join", "order", "bond")

    def __init__(self, text: str) -> None:
        self.s = re.sub(r"\s+", "", text)
        self.i = 0
        self.operator = ""

    def fail(self, msg: str) -> LocationError:
        return LocationError(f"{msg} at offset {self.i} in '{self.s}'")

    def parse(self) -> Location:
        parts = self.expr()
        if self.i != len(self.s):
            raise self.fail("trailing characters")
        if not parts:
            raise self.fail("empty location")
        return Location(parts, self.operator, self.s)

    def expect(self, c: str) -> None:
        if self.i >= len(self.s) or self.s[self.i] != c:
            raise self.fail(f"expected '{c}'")
        self.i += 1

    def expr(self) -> list[Part]:
        s = self.s
        for kw in self.KEYWORDS:
            if s.startswith(kw + "(", self.i):
                self.i += len(kw) + 1
                if kw == "complement":
                    inner = self.expr()
                    self.expect(")")
                    return [Part(p.start, p.end, -p.strand, p.fuzzy_start,
                                 p.fuzzy_end, p.remote) for p in reversed(inner)]
                if kw in ("join", "order"):
                    if not self.operator:
                        self.operator = kw
                parts = self.expr()
                while self.i < len(s) and s[self.i] == ",":
                    self.i += 1
                    parts.extend(self.expr())
                self.expect(")")
                return parts
        return [self.span()]

    def pos(self) -> tuple[int, int, bool]:
        """Parse one position; returns (low, high, fuzzy) 1-based."""
        m = _ONEOF_RE.match(self.s, self.i)
        if m:
            self.i = m.end()
            a, b = int(m.group(1)), int(m.group(2))
            return min(a, b), max(a, b), True
        m = _POS_RE.match(self.s, self.i)
        if not m:
            raise self.fail("expected position")
        self.i = m.end()
        v = int(m.group(2))
        return v, v, bool(m.group(1))

    def span(self) -> Part:
        remote = None
        m = _ACC_RE.match(self.s, self.i)
        if m:
            remote = m.group(1)
            self.i = m.end()
        lo, _, fz_lo = self.pos()
        s = self.s
        if s.startswith("..", self.i):
            self.i += 2
            _, hi, fz_hi = self.pos()
            if hi < lo:
                raise self.fail("end before start")
            return Part(lo - 1, hi, 1, fz_lo, fz_hi, remote)
        if self.i < len(s) and s[self.i] == "^":
            self.i += 1
            self.pos()
            return Part(lo, lo, 1, False, False, remote)  # zero-length site
        return Part(lo - 1, lo, 1, fz_lo, fz_lo, remote)


def parse_location(text: str) -> Location:
    """Parse an INSDC location string (raises LocationError)."""
    return _LocParser(text).parse()


def format_location(parts: list[Part]) -> str:
    """Format parts (transcription order) as an INSDC location string."""
    def one(p: Part) -> str:
        a = ("<" if p.fuzzy_start else "") + str(p.start + 1)
        b = (">" if p.fuzzy_end else "") + str(p.end)
        return a if p.end - p.start == 1 and a == b else f"{a}..{b}"
    if all(p.strand == -1 for p in parts):
        inner = [one(p) for p in reversed(parts)]
        body = inner[0] if len(inner) == 1 else "join(" + ",".join(inner) + ")"
        return f"complement({body})"
    items = [one(p) if p.strand == 1 else f"complement({one(p)})" for p in parts]
    return items[0] if len(items) == 1 else "join(" + ",".join(items) + ")"


def spliced_seq(seq: str, loc: Location) -> str:
    """Concatenate the parts of loc in order (reverse-complementing minus
    strand parts). Uppercase, U->T. Raises LocationError for remote or
    out-of-range parts."""
    out = []
    n = len(seq)
    for p in loc.parts:
        if p.remote:
            raise LocationError(f"remote part {p.remote}")
        if p.start < 0 or p.end > n:
            raise LocationError(f"part {p.start + 1}..{p.end} outside sequence of length {n}")
        s = seq[p.start:p.end]
        out.append(revcomp(s) if p.strand == -1 else s)
    return "".join(out).upper().replace("U", "T")


def spliced_indices(loc: Location, pos: int, strand: int = 0) -> list[int]:
    """All 0-based indices within spliced_seq(loc) where genomic 0-based
    position pos appears (several if parts overlap, e.g. frameshift joins).
    If strand is nonzero, only parts on that strand are considered."""
    res = []
    off = 0
    for p in loc.parts:
        if not p.remote and p.start <= pos < p.end and (strand == 0 or p.strand == strand):
            res.append(off + (pos - p.start if p.strand == 1 else p.end - 1 - pos))
        off += len(p)
    return res


# ---------------------------------------------------------------------------
# Translation
# ---------------------------------------------------------------------------

_TE_RE = re.compile(r"\(\s*pos\s*:\s*(.+?)\s*,\s*aa\s*:\s*([A-Za-z]+)\s*\)")


def parse_transl_except(value: str) -> list[tuple[Location, str]]:
    """Parse a /transl_except value into (location, one-letter aa) pairs.
    Unknown amino acid names map to 'X'."""
    out = []
    for m in _TE_RE.finditer(value):
        loc = parse_location(m.group(1))
        aa = AA3_TO_1.get(m.group(2).upper(), "X")
        out.append((loc, aa))
    if not out:
        raise LocationError(f"cannot parse transl_except '{value}'")
    return out


def transl_except_index(cds_loc: Location, te_loc: Location, codon_start: int = 1) -> Optional[int]:
    """Codon index (0-based, after codon_start trimming) within the CDS of a
    /transl_except location, or None if it does not map into the CDS."""
    off = codon_start - 1
    cands = spliced_indices(cds_loc, te_loc.five_prime_pos(), te_loc.strand)
    cands = [c for c in cands if c >= off]
    if not cands:
        return None
    aligned = [c for c in cands if (c - off) % 3 == 0]
    return ((aligned or cands)[0] - off) // 3


def apply_transl_except(aa: str, excepts: dict[int, str]) -> str:
    """Substitute amino acids at codon indices. An index equal to len(aa)
    appends (an incomplete terminal codon completed by the exception)."""
    lst = list(aa)
    for i in sorted(excepts):
        if 0 <= i < len(lst):
            lst[i] = excepts[i]
        elif i == len(lst):
            lst.append(excepts[i])
    return "".join(lst)


def translate_cds(nt: str, table: int = 1, codon_start: int = 1,
                  partial_5: bool = False, partial_3: bool = False,
                  transl_except: Optional[dict[int, str]] = None) -> tuple[str, list[str]]:
    """Translate a spliced CDS nucleotide sequence the way GenBank does.

    * trims codon_start-1 leading bases;
    * 5'-complete CDS: a start codon of the table is translated as 'M';
    * transl_except: {codon index: aa}; an index one past the last complete
      codon completes an incomplete terminal codon (e.g. TA + polyA = TAA);
    * 3'-partial: a trailing incomplete codon is translated if its first two
      bases determine the amino acid (as NCBI does), else dropped;
    * a single terminal '*' is stripped; remaining '*' -> flag internal_stop
      (unless placed by a transl_except).

    Returns (protein, flags).
    """
    flags: list[str] = []
    tr = get_translator(table)
    te = dict(transl_except or {})
    nt = nt[codon_start - 1:]
    n = len(nt) // 3
    rem = len(nt) % 3
    aa = [tr.aa(nt[3 * i:3 * i + 3]) for i in range(n)]

    if rem:
        if n in te:
            aa.append(te[n])
        elif partial_3:
            if rem == 2:
                x = tr.aa(nt[3 * n:] + "N")
                if x != "X":
                    aa.append(x)
        else:
            flags.append("incomplete_codon")

    if aa and not partial_5 and codon_start == 1 and 0 not in te:
        if tr.is_start(nt[0:3]):
            aa[0] = "M"
        elif aa[0] != "M":
            flags.append("nonstandard_start")

    for i, a in te.items():
        if 0 <= i < len(aa):
            aa[i] = a
        else:
            flags.append("transl_except_out_of_range")

    if aa and aa[-1] == "*":
        aa.pop()
    elif not partial_3:
        flags.append("no_stop")

    if any(a == "*" and i not in te for i, a in enumerate(aa)):
        flags.append("internal_stop")
    return "".join(aa), flags


def slice_mature(parent_loc: Location, parent_aa: str, mature_loc: Location,
                 codon_start: int = 1) -> tuple[Optional[str], list[str]]:
    """Slice a mature peptide out of its parent CDS protein.

    The mature peptide's 5' and 3' genomic ends are mapped to positions in the
    parent's spliced coordinates (so joins and frameshift overlaps work); when
    a base maps to several positions (overlapping frameshift parts) the
    combination whose length best matches the mature feature, then the most
    codon-aligned, is used.

    Returns (peptide or None if not inside the parent, flags). Flags:
    no_parent, frame_mismatch.
    """
    strand = mature_loc.strand
    if strand == 0 or strand != parent_loc.strand:
        return None, ["no_parent"]
    off = codon_start - 1
    s_c = spliced_indices(parent_loc, mature_loc.five_prime_pos(), strand)
    e_c = spliced_indices(parent_loc, mature_loc.three_prime_pos(), strand)
    mlen = len(mature_loc)
    best = None
    for s in s_c:
        for e in e_c:
            if e < s:
                continue
            score = (abs((e - s + 1) - mlen),
                     int((s - off) % 3 != 0) + int((e + 1 - off) % 3 != 0))
            if best is None or score < best[0]:
                best = (score, s, e)
    if best is None:
        return None, ["no_parent"]
    flags = []
    (lendiff, misaligned), s, e = best
    if misaligned or lendiff or s < off:
        flags.append("frame_mismatch")
    a0 = max(0, (s - off) // 3)
    a1 = -(-(e + 1 - off) // 3)  # ceil
    pep = parent_aa[a0:a1]
    if pep.endswith("*"):
        pep = pep[:-1]
    return pep, flags


# ---------------------------------------------------------------------------
# GenBank parsing (streaming)
# ---------------------------------------------------------------------------

@dataclass
class Feature:
    """A feature-table entry."""
    type: str
    location_text: str
    qualifiers: dict[str, list[Optional[str]]] = field(default_factory=dict)
    _loc: Optional[Location] = None
    _loc_error: Optional[str] = None

    def q(self, name: str, default: Optional[str] = None) -> Optional[str]:
        """First value of a qualifier (None for valueless qualifiers)."""
        v = self.qualifiers.get(name)
        return v[0] if v else default

    def has(self, name: str) -> bool:
        return name in self.qualifiers

    @property
    def location(self) -> Location:
        """Parsed location (raises LocationError)."""
        if self._loc is None:
            if self._loc_error is not None:
                raise LocationError(self._loc_error)
            try:
                self._loc = parse_location(self.location_text)
            except LocationError as e:
                self._loc_error = str(e)
                raise
        return self._loc


@dataclass
class Record:
    """A GenBank record (only the parts gb2aa needs)."""
    name: str = ""
    accession: str = ""
    version: str = ""
    length: int = 0
    topology: str = "linear"
    locus_moltype: str = ""
    seq: str = ""
    features: list[Feature] = field(default_factory=list)

    @property
    def acc(self) -> str:
        return self.version or self.accession or self.name

    @property
    def mol_type(self) -> str:
        for f in self.features:
            if f.type == "source" and f.q("mol_type"):
                return f.q("mol_type") or ""
        return self.locus_moltype

    def source_qualifier(self, name: str) -> Optional[str]:
        for f in self.features:
            if f.type == "source" and f.has(name):
                return f.q(name)
        return None


def build_record(seq: str, features: Iterable[tuple[str, str, dict]] = (),
                 acc: str = "TEST1.1", topology: str = "linear") -> Record:
    """Build a Record by hand (used by tests). features are
    (type, location string, {qualifier: value or list of values})."""
    feats = []
    for ftype, loc, quals in features:
        q: dict[str, list[Optional[str]]] = {}
        for k, v in quals.items():
            q[k] = list(v) if isinstance(v, (list, tuple)) else [v]
        feats.append(Feature(ftype, loc, q))
    return Record(name=acc.split(".")[0], accession=acc.split(".")[0], version=acc,
                  length=len(seq), topology=topology, seq=seq, features=feats)


def open_text(path: str) -> TextIO:
    """Open a plain or gzipped text file, or stdin for '-'."""
    if path == "-":
        return sys.stdin
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", errors="replace")
    return open(path, "r", errors="replace")


def iter_record_lines(fh: Iterable[str],
                      keep: Optional[Callable[[str, str, str], bool]] = None,
                      skipped: Optional[list[int]] = None) -> Iterator[list[str]]:
    """Yield the lines of each record (up to, not including, '//').

    keep(locus_name, accession, version) is called once per record, when the
    VERSION line (or FEATURES/ORIGIN if there is none) is reached; if it
    returns False the rest of the record is skipped without being stored.
    skipped[0] is incremented for each record skipped that way.
    """
    lines: list[str] = []
    skipping = False
    decided = keep is None
    name = acc = ver = ""
    for line in fh:
        if line.startswith("//"):
            if lines and not skipping:
                yield lines
            lines = []
            skipping = False
            decided = keep is None
            name = acc = ver = ""
            continue
        if skipping:
            continue
        line = line.rstrip("\r\n")
        if not lines and not line.strip():
            continue
        lines.append(line)
        if not decided:
            if line.startswith("LOCUS"):
                t = line.split()
                name = t[1] if len(t) > 1 else ""
            elif line.startswith("ACCESSION"):
                t = line.split()
                acc = t[1] if len(t) > 1 else ""
            elif line.startswith(("VERSION", "FEATURES", "ORIGIN")):
                if line.startswith("VERSION"):
                    t = line.split()
                    ver = t[1] if len(t) > 1 else ""
                decided = True
                if keep is not None and not keep(name, acc, ver):
                    skipping = True
                    lines = []
                    if skipped is not None:
                        skipped[0] += 1
    if lines and not skipping:
        if any(x.startswith("LOCUS") for x in lines):
            log.warning("input ends without '//' after record starting '%s'", lines[0][:60])
            yield lines
        else:
            log.warning("ignoring %d trailing lines that are not a GenBank record", len(lines))


_SEQ_DELETE = str.maketrans("", "", "0123456789 \t")


def parse_qualifiers(lines: list[str]) -> dict[str, list[Optional[str]]]:
    """Parse qualifier lines (already stripped of the 21-column indent)."""
    quals: dict[str, list[Optional[str]]] = {}
    name: Optional[str] = None
    vals: Optional[list[str]] = None
    in_quote = False

    def flush() -> None:
        if name is None:
            return
        if vals is None:
            quals.setdefault(name, []).append(None)
            return
        joiner = "" if name == "translation" else " "
        v = joiner.join(vals)
        if len(v) >= 2 and v[0] == '"' and v[-1] == '"':
            v = v[1:-1].replace('""', '"')
        elif v.startswith('"'):
            v = v[1:]
        quals.setdefault(name, []).append(v)

    for s in lines:
        if not in_quote and s.startswith("/"):
            flush()
            body = s[1:]
            n, eq, v = body.partition("=")
            name = n.strip()
            if eq:
                vals = [v]
                in_quote = v.count('"') % 2 == 1
            else:
                vals = None
                in_quote = False
        elif name is not None:
            if vals is None:
                vals = []
            vals.append(s)
            if s.count('"') % 2 == 1:
                in_quote = not in_quote
    flush()
    return quals


def parse_record(lines: list[str]) -> Record:
    """Parse one GenBank record from its lines (ValueError if no LOCUS)."""
    if not any(x.startswith("LOCUS") for x in lines):
        raise ValueError("no LOCUS line")
    rec = Record()
    section = ""
    seq_chunks: list[str] = []
    cur_type: Optional[str] = None
    cur_loc: list[str] = []
    cur_quals: list[str] = []

    def end_feature() -> None:
        if cur_type is not None:
            rec.features.append(Feature(cur_type, "".join(cur_loc), parse_qualifiers(cur_quals)))

    for line in lines:
        if line and line[0] != " ":
            if section == "FEATURES":
                end_feature()
                cur_type = None
            key = line.split(None, 1)[0] if line.strip() else ""
            section = key
            if key == "LOCUS":
                t = line.split()
                rec.name = t[1] if len(t) > 1 else ""
                low = [x.lower() for x in t]
                rec.topology = "circular" if "circular" in low else "linear"
                for i, x in enumerate(low):
                    if x in ("bp", "aa") and i > 0 and t[i - 1].isdigit():
                        rec.length = int(t[i - 1])
                        if i + 1 < len(t) and t[i + 1].lower() not in ("linear", "circular"):
                            rec.locus_moltype = t[i + 1]
            elif key == "ACCESSION":
                t = line.split()
                rec.accession = t[1] if len(t) > 1 else ""
            elif key == "VERSION":
                t = line.split()
                rec.version = t[1] if len(t) > 1 else ""
            elif key == "ORIGIN":
                pass
            continue
        if section == "FEATURES":
            if len(line) > 5 and line.startswith("     ") and line[5] != " ":
                end_feature()
                t = line.split(None, 1)
                cur_type = t[0]
                cur_loc = [t[1].strip()] if len(t) > 1 else []
                cur_quals = []
            elif cur_type is not None:
                s = line.strip()
                if not s:
                    continue
                if cur_quals or s.startswith("/"):
                    cur_quals.append(s)
                else:
                    cur_loc.append(s)
        elif section == "ORIGIN":
            seq_chunks.append(line.translate(_SEQ_DELETE))
    if section == "FEATURES":
        end_feature()
    rec.seq = "".join(seq_chunks)
    if rec.length and rec.seq and len(rec.seq) != rec.length:
        log.warning("%s: LOCUS length %d but sequence length %d", rec.acc, rec.length, len(rec.seq))
    return rec


def iter_records(fh: Iterable[str],
                 keep: Optional[Callable[[str, str, str], bool]] = None,
                 stats: Optional[dict[str, int]] = None) -> Iterator[Record]:
    """Stream parsed records; unparseable records are logged and skipped."""
    skipped = [0]
    for lines in iter_record_lines(fh, keep, skipped):
        try:
            yield parse_record(lines)
        except Exception as e:  # never stop on a bad record
            log.warning("skipping unparseable record '%s': %s", lines[0][:60], e)
            if stats is not None:
                stats["bad_records"] = stats.get("bad_records", 0) + 1
    if stats is not None:
        stats["records_filtered_out"] = stats.get("records_filtered_out", 0) + skipped[0]


# ---------------------------------------------------------------------------
# Record processing
# ---------------------------------------------------------------------------

REPORT_COLUMNS = [
    "record_acc", "feature_type", "feature_index", "protein_id",
    "parent_protein_id", "product", "gene", "location", "strand",
    "partial_5", "partial_3", "codon_start", "transl_table", "source_of_aa",
    "given_vs_translated", "flags", "length_aa", "mol_type", "topology",
]


@dataclass
class Options:
    """Run options (mirrors the command line)."""
    table: int = 1
    mature: bool = True
    skip_pseudo: bool = False
    verify: bool = True
    only_cds: bool = False


@dataclass
class Emitted:
    """One output protein sequence plus its report row."""
    record_acc: str
    feature_type: str
    feature_index: int
    aa: str
    source_of_aa: str
    location: str
    strand: int = 0
    protein_id: str = ""
    parent_protein_id: str = ""
    product: str = ""
    gene: str = ""
    partial_5: bool = False
    partial_3: bool = False
    codon_start: Optional[int] = None
    transl_table: Optional[int] = None
    given_vs_translated: str = "na"
    flags: list[str] = field(default_factory=list)
    mol_type: str = ""
    topology: str = ""

    @property
    def seq_id(self) -> str:
        return self.protein_id or f"{self.record_acc}|{self.feature_type}|{self.feature_index}"

    def fasta(self) -> str:
        """FASTA entry (unwrapped)."""
        hdr = f">{self.seq_id}"
        if self.product:
            hdr += " " + _clean(self.product)
        hdr += f" [{self.record_acc}:{self.location}]"
        if self.flags:
            hdr += " flags=" + ";".join(self.flags)
        return f"{hdr}\n{self.aa}\n"

    def report_row(self) -> str:
        strand = {1: "+", -1: "-", 0: "mixed"}.get(self.strand, ".")
        vals = [self.record_acc, self.feature_type, self.feature_index,
                self.protein_id, self.parent_protein_id, self.product,
                self.gene, self.location, strand, int(self.partial_5),
                int(self.partial_3),
                "" if self.codon_start is None else self.codon_start,
                "" if self.transl_table is None else self.transl_table,
                self.source_of_aa, self.given_vs_translated,
                ";".join(self.flags), len(self.aa), self.mol_type,
                self.topology]
        return "\t".join(_clean(str(v)) for v in vals) + "\n"


def _clean(s: str) -> str:
    return s.replace("\t", " ").replace("\n", " ").replace("\r", " ")


def _int_qual(f: Feature, name: str, default: int, flags: list[str]) -> int:
    v = f.q(name)
    if v is None:
        return default
    try:
        return int(v.strip())
    except ValueError:
        flags.append(f"bad_{name}")
        return default


def _exception_flags(f: Feature) -> list[str]:
    flags = []
    exc = " ".join(x for x in f.qualifiers.get("exception", []) if x)
    low = exc.lower()
    if f.has("ribosomal_slippage") or "ribosomal slippage" in low:
        flags.append("ribosomal_slippage")
    if "rna editing" in low:
        flags.append("rna_editing")
    if exc:
        flags.append("exception=" + exc.replace(";", ","))
    return flags


def _localize(loc: Location, rec: Record) -> Location:
    """Treat remote parts that name this record as local."""
    own = {rec.acc, rec.accession, rec.version, rec.name}
    own.discard("")
    for p in loc.parts:
        if p.remote and (p.remote in own or p.remote.split(".")[0] == rec.accession):
            p.remote = None
    return loc


def _translate_feature(rec: Record, f: Feature, loc: Location, table: int,
                       codon_start: int) -> tuple[str, list[str]]:
    """Re-translate a CDS feature from the record sequence."""
    if not rec.seq:
        raise LocationError("record has no sequence")
    nt = spliced_seq(rec.seq, loc)
    te: dict[int, str] = {}
    flags: list[str] = []
    for v in f.qualifiers.get("transl_except", []):
        if not v:
            continue
        for te_loc, aa in parse_transl_except(v):
            _localize(te_loc, rec)
            idx = transl_except_index(loc, te_loc, codon_start)
            if idx is None:
                flags.append("transl_except_outside_cds")
            else:
                te[idx] = aa
    if codon_start not in (1, 2, 3):
        flags.append("bad_codon_start")
        codon_start = 1
    aa, tflags = translate_cds(nt, table, codon_start, loc.partial_5, loc.partial_3, te)
    return aa, flags + tflags


def process_record(rec: Record, opts: Options, stats: Optional[dict[str, int]] = None) -> Iterator[Emitted]:
    """Yield Emitted proteins for one record. Errors in individual features
    are logged and the feature is skipped."""
    st = stats if stats is not None else {}

    def bump(k: str, n: int = 1) -> None:
        st[k] = st.get(k, 0) + n

    mol_type = rec.mol_type
    topology = rec.topology
    acc = rec.acc
    cds_feats = [f for f in rec.features if f.type == "CDS"]
    parents: list[tuple[Location, str, str, int]] = []  # loc, aa, protein_id, codon_start

    for idx, f in enumerate(cds_feats, 1):
        try:
            flags: list[str] = []
            given = f.q("translation")
            if given is not None:
                given = re.sub(r"\s+", "", given)
            pseudo = f.has("pseudo") or f.has("pseudogene")
            if pseudo:
                flags.append("pseudo")
            if pseudo and opts.skip_pseudo:
                bump("cds_skipped_pseudo")
                continue
            flags += _exception_flags(f)
            table = _int_qual(f, "transl_table", 1, flags)
            if table not in CODON_TABLES:
                flags.append(f"unknown_transl_table_{table}")
                table = 1
            codon_start = _int_qual(f, "codon_start", 1, flags)
            loc: Optional[Location] = None
            translated: Optional[str] = None
            tflags: list[str] = []
            try:
                loc = _localize(f.location, rec)
                if given is None or opts.verify:
                    translated, tflags = _translate_feature(rec, f, loc, table, codon_start)
            except LocationError as e:
                err = str(e)
                if given is None:
                    if "no sequence" in err:
                        log.debug("%s CDS %d: no /translation and no sequence", acc, idx)
                        bump("cds_no_sequence")
                    else:
                        log.warning("%s CDS %d (%s): cannot translate: %s",
                                    acc, idx, f.location_text, err)
                        bump("cds_failed")
                    continue
                flags.append("remote_location" if "remote" in err else
                             "no_sequence" if "no sequence" in err else "untranslatable")
            if given:
                aa = given
                source = "given"
                if translated is None:
                    cmp = "na"
                else:
                    cmp = "match" if translated == given else "mismatch"
                if cmp == "mismatch":
                    bump("cds_mismatch")
                    if not any(x.startswith("exception=") for x in flags):
                        log.warning("%s CDS %d (%s): given translation differs from re-translation",
                                    acc, idx, f.q("protein_id") or f.location_text)
                if "*" in aa.rstrip("*"):
                    flags.append("internal_stop")
            else:
                if translated is None:
                    bump("cds_failed")
                    continue
                aa = translated
                source = "translated"
                cmp = "na"
                flags += tflags
                if not pseudo:
                    flags.append("no_given_translation")
            pid = f.q("protein_id") or ""
            if loc is not None:
                parents.append((loc, aa, pid, codon_start))
            bump("cds")
            yield Emitted(
                record_acc=acc, feature_type="CDS", feature_index=idx, aa=aa,
                source_of_aa=source, location=f.location_text,
                strand=loc.strand if loc else 0, protein_id=pid,
                product=f.q("product") or "", gene=f.q("gene") or "",
                partial_5=loc.partial_5 if loc else False,
                partial_3=loc.partial_3 if loc else False,
                codon_start=codon_start, transl_table=table,
                given_vs_translated=cmp, flags=flags, mol_type=mol_type,
                topology=topology)
        except Exception as e:
            log.warning("%s CDS %d: skipped: %s", acc, idx, e)
            bump("bad_features")

    if opts.mature and not opts.only_cds:
        counters: dict[str, int] = {}
        for f in rec.features:
            if f.type not in MATURE_TYPES:
                continue
            counters[f.type] = counters.get(f.type, 0) + 1
            idx = counters[f.type]
            try:
                flags = []
                loc = _localize(f.location, rec)
                given = f.q("translation")
                parent_pid = ""
                if given:
                    aa = re.sub(r"\s+", "", given)
                    source = "given"
                else:
                    best = None
                    for p_loc, p_aa, p_pid, p_cs in parents:
                        pep, pflags = slice_mature(p_loc, p_aa, loc, p_cs)
                        if pep is None:
                            continue
                        key = len(pflags)
                        if best is None or key < best[0]:
                            best = (key, pep, pflags, p_pid)
                    if best is None:
                        log.warning("%s %s %d (%s): no parent CDS", acc, f.type, idx, f.location_text)
                        bump("mature_no_parent")
                        continue
                    _, aa, pflags, parent_pid = best
                    flags += pflags
                    source = "sliced"
                if not aa:
                    bump("mature_empty")
                    continue
                bump("mature")
                yield Emitted(
                    record_acc=acc, feature_type=f.type, feature_index=idx, aa=aa,
                    source_of_aa=source, location=f.location_text,
                    strand=loc.strand, protein_id=f.q("protein_id") or "",
                    parent_protein_id=parent_pid, product=f.q("product") or "",
                    gene=f.q("gene") or "", partial_5=loc.partial_5,
                    partial_3=loc.partial_3, flags=flags, mol_type=mol_type,
                    topology=topology)
            except Exception as e:
                log.warning("%s %s %d: skipped: %s", acc, f.type, idx, e)
                bump("bad_features")


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def load_accessions(path: str) -> tuple[set[str], set[str]]:
    """Read accessions (first whitespace token per line, '#' comments).
    Returns (versioned, unversioned) sets."""
    versioned: set[str] = set()
    unversioned: set[str] = set()
    with open_text(path) as fh:
        for line in fh:
            t = line.split("#", 1)[0].split()
            if not t:
                continue
            a = t[0].lstrip(">")
            (versioned if re.search(r"\.\d+$", a) else unversioned).add(a)
    return versioned, unversioned


def make_keep(acc_sets: Optional[tuple[set[str], set[str]]],
              found: set[str]) -> Optional[Callable[[str, str, str], bool]]:
    """Build the record filter for iter_record_lines."""
    if acc_sets is None:
        return None
    versioned, unversioned = acc_sets

    def keep(name: str, acc: str, ver: str) -> bool:
        if ver and ver in versioned:
            found.add(ver)
            return True
        base = acc or (ver.split(".")[0] if ver else "") or name
        if base in unversioned:
            found.add(base)
            return True
        if not acc and not ver and name in versioned:
            found.add(name)
            return True
        return False
    return keep


def process_stream(fh: Iterable[str], opts: Options, fasta: TextIO,
                   report: Optional[TextIO], stats: dict[str, int],
                   acc_sets: Optional[tuple[set[str], set[str]]] = None,
                   found: Optional[set[str]] = None) -> None:
    """Process all records of one input stream, writing FASTA and report."""
    keep = make_keep(acc_sets, found if found is not None else set())
    for rec in iter_records(fh, keep, stats):
        stats["records"] = stats.get("records", 0) + 1
        try:
            items = list(process_record(rec, opts, stats))
        except Exception as e:
            log.warning("skipping record %s: %s", rec.acc, e)
            stats["bad_records"] = stats.get("bad_records", 0) + 1
            continue
        if not items:
            stats["records_without_proteins"] = stats.get("records_without_proteins", 0) + 1
        for em in items:
            fasta.write(em.fasta())
            if report is not None:
                report.write(em.report_row())


def _worker_init(level: int) -> None:
    logging.basicConfig(level=level, format="gb2aa: %(levelname)s: %(message)s")


def _process_file_to_temp(args: tuple) -> tuple[str, str, str, dict[str, int], set[str]]:
    """Multiprocessing worker: process one file into temp FASTA/report files."""
    path, opts, acc_sets, tmpdir, want_report = args
    stats: dict[str, int] = {}
    found: set[str] = set()
    fd, fa = tempfile.mkstemp(suffix=".faa", dir=tmpdir)
    os.close(fd)
    rp = ""
    try:
        rep = None
        if want_report:
            fd, rp = tempfile.mkstemp(suffix=".tsv", dir=tmpdir)
            os.close(fd)
            rep = open(rp, "w")
        with open(fa, "w") as fo, open_text(path) as fh:
            process_stream(fh, opts, fo, rep, stats, acc_sets, found)
        if rep is not None:
            rep.close()
    except OSError as e:
        log.error("%s: %s", path, e)
        stats["bad_files"] = stats.get("bad_files", 0) + 1
    return path, fa, rp, stats, found


def main(argv: Optional[list[str]] = None) -> int:
    """Command-line entry point."""
    ap = argparse.ArgumentParser(
        description="Extract amino acid sequences from nucleotide GenBank flat files.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("inputs", nargs="+", help="GenBank files (plain or .gz), or - for stdin")
    ap.add_argument("-o", "--output", default="-", help="protein FASTA output")
    ap.add_argument("--report", default=None, help="TSV report output")
    ap.add_argument("--accessions", default=None,
                    help="text file of accessions to process (with version = exact, without = any version)")
    ap.add_argument("--mature", action=argparse.BooleanOptionalAction, default=True,
                    help="emit mat_peptide/sig_peptide/proprotein/transit_peptide/propeptide")
    ap.add_argument("--skip-pseudo", action="store_true", help="skip /pseudo and /pseudogene CDS")
    ap.add_argument("--no-verify", action="store_true",
                    help="do not re-translate CDS that have /translation")
    ap.add_argument("--only-cds", action="store_true", help="emit CDS only (no mature peptides)")
    ap.add_argument("--jobs", type=int, default=1, help="parallel processes (one file per process)")
    ap.add_argument("-v", "--verbose", action="store_true", help="debug logging")
    ap.add_argument("-q", "--quiet", action="store_true", help="errors only")
    a = ap.parse_args(argv)

    level = logging.DEBUG if a.verbose else logging.ERROR if a.quiet else logging.WARNING
    _worker_init(level)

    opts = Options(mature=a.mature, skip_pseudo=a.skip_pseudo,
                   verify=not a.no_verify, only_cds=a.only_cds)
    acc_sets = load_accessions(a.accessions) if a.accessions else None

    fasta = sys.stdout if a.output == "-" else open(a.output, "w")
    report = open(a.report, "w") if a.report else None
    if report is not None:
        report.write("\t".join(REPORT_COLUMNS) + "\n")

    stats: dict[str, int] = {}
    found: set[str] = set()

    def merge(st: dict[str, int]) -> None:
        for k, v in st.items():
            stats[k] = stats.get(k, 0) + v

    files = [p for p in a.inputs if p != "-"]
    try:
        if a.jobs > 1 and len(files) > 1:
            tmpdir = tempfile.mkdtemp(prefix="gb2aa_",
                                      dir=None if a.output == "-" else os.path.dirname(os.path.abspath(a.output)))
            try:
                jobs = [(p, opts, acc_sets, tmpdir, report is not None) for p in files]
                with multiprocessing.Pool(min(a.jobs, len(files)), _worker_init, (level,)) as pool:
                    # imap keeps input order so output order is deterministic
                    for path, fa, rp, st, fnd in pool.imap(_process_file_to_temp, jobs):
                        merge(st)
                        found |= fnd
                        for src, dst in ((fa, fasta), (rp, report)):
                            if src and dst is not None:
                                with open(src) as fh:
                                    shutil.copyfileobj(fh, dst)
                                os.remove(src)
                if "-" in a.inputs:
                    process_stream(sys.stdin, opts, fasta, report, stats, acc_sets, found)
            finally:
                shutil.rmtree(tmpdir, ignore_errors=True)
        else:
            for path in a.inputs:
                st: dict[str, int] = {}
                try:
                    with open_text(path) as fh:
                        process_stream(fh, opts, fasta, report, st, acc_sets, found)
                except OSError as e:
                    log.error("%s: %s", path, e)
                    st["bad_files"] = st.get("bad_files", 0) + 1
                merge(st)
    finally:
        if fasta is not sys.stdout:
            fasta.close()
        else:
            fasta.flush()
        if report is not None:
            report.close()

    if acc_sets is not None:
        missing = (acc_sets[0] | acc_sets[1]) - found
        stats["accessions_not_found"] = len(missing)
        if missing:
            log.warning("%d requested accessions not found, e.g. %s",
                        len(missing), ", ".join(sorted(missing)[:5]))
    log.info("summary: %s", " ".join(f"{k}={v}" for k, v in sorted(stats.items())))
    sys.stderr.write("gb2aa: " + " ".join(f"{k}={v}" for k, v in sorted(stats.items())) + "\n")
    return 1 if stats.get("bad_files") else 0


if __name__ == "__main__":
    sys.exit(main())
