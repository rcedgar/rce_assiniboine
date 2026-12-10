#!/usr/bin/env python3
"""Extract the viroid / viroid-like subset of Lee 2023 Table S1 (mmc1.xlsx) to FASTA.

Included:
  - match_type in --keep (default: viroid, satellite RNA, virus). The "virus" records
    are all Kolmioviridae/Deltavirus, i.e. ribozyviruses: no RdRp, host Pol II.
  - any record whose uniref90_tax matches --keep-tax (default: ambiviruses and
    mitoviruses). These do encode an RdRp, but are viroid-like: circular, paired
    self-cleaving ribozymes in both polarities (the mitovirus HHR aligns to Eggplant
    latent viroid at 96% identity). Kept regardless of match_type, which for these is a
    low-coverage nearest-ViroidDB-match label (often just the HHR motif).

Excluded: retrozyme (LTR retroelement, DNA intermediate), retroviroid (retroviroid-like
DNA), and unannotated records with no ViroidDB match and no kept uniref90_tax.

Sequences are stored as RNA in the spreadsheet and written as DNA (U -> T).

Example (from bash/):
  python3 ../py/lee2023_extract_fasta.py \\
      --xlsx ../vle_notgenbank_rce/Lee2023/mmc1.xlsx \\
      --out  ../vle_notgenbank_rce/Lee2023/mmc1_viroid_like.fa
"""
import argparse, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xlsx_reader import sheets

DEFAULT_KEEP = ["viroid", "satellite RNA", "virus"]
# "ambi" alone would also match the fungus Mucor ambiguus
DEFAULT_KEEP_TAX = r"ambivirus|ambi-like virus|mitovirus"
# how a kept uniref90_tax is labelled in the FASTA header and the kept_as column
TAX_LABELS = [("mitovirus", r"mitovirus"), ("ambivirus", r"ambivirus|ambi-like virus")]

FIELDS = ("vdsearch_id", "source", "unit_length", "match_type", "match_family",
          "match_species", "match_accession", "match_pident", "match_qcov",
          "symmetric", "has_ribozymes", "rz_clan", "rz_family",
          "uniref90_tax", "uniref90_theader_short", "ani90_cluster")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--xlsx", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--keep", nargs="+", default=DEFAULT_KEEP,
                    help="match_type values to keep")
    ap.add_argument("--keep-tax", default=DEFAULT_KEEP_TAX,
                    help="regex on uniref90_tax; matches are kept whatever match_type says")
    ap.add_argument("--tsv", help="optional metadata TSV for the kept records")
    args = ap.parse_args()

    keep = set(args.keep)
    keep_tax = re.compile(args.keep_tax, re.I) if args.keep_tax else None

    _name, rows = next(sheets(args.xlsx))
    hdr = rows[0]
    col = {k: hdr.index(k) for k in FIELDS + ("seq",)}

    counts, n = {}, 0
    tsv = open(args.tsv, "w") if args.tsv else None
    if tsv:
        tsv.write("kept_as\t" + "\t".join(FIELDS) + "\n")
    with open(args.out, "w") as f:
        for r in rows[1:]:
            g = lambda k: r[col[k]] if col[k] < len(r) else None
            mt, tax = g("match_type"), g("uniref90_tax")
            by_tax = bool(keep_tax and tax and keep_tax.search(tax))
            if mt not in keep and not by_tax:
                continue
            # a kept uniref90_tax wins: it is a specific protein-level assignment
            kept_as = mt
            if by_tax:
                kept_as = next((lab for lab, pat in TAX_LABELS
                                if re.search(pat, tax, re.I)), "uniref90_tax")
            species = tax if by_tax else (g("match_species") or "NA")
            f.write(">%s type=%s species=%s source=%s len=%s symmetric=%s rz=%s\n%s\n" % (
                g("vdsearch_id"), kept_as.replace(" ", "_"), species.replace(" ", "_"),
                g("source"), g("unit_length"), g("symmetric"), g("rz_clan") or "none",
                g("seq").upper().replace("U", "T")))
            if tsv:
                tsv.write(kept_as + "\t" + "\t".join(
                    str(g(k)) if g(k) is not None else "" for k in FIELDS) + "\n")
            counts[kept_as] = counts.get(kept_as, 0) + 1
            n += 1
    if tsv:
        tsv.close()
    for k in sorted(counts, key=lambda k: -counts[k]):
        print("%8d  %s" % (counts[k], k))
    print("%8d  total -> %s" % (n, args.out))

main()
