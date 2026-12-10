#!/usr/bin/env python3
"""Compare NCBI Virus vs. Nucleotide GenBank records downloaded by
gb_ncbi_download_records.py (Virus_TAXID.gb vs. Nucleotide_TAXID.gb).

Both come from nuccore, so a Virus record is expected to duplicate a Nucleotide
record. Records are matched by accession (version ignored for matching) across
all files, and also checked per taxid file pair.

For each matched pair the record text is compared section by section:
  identical   full text identical
  same        identical after ignoring the LOCUS date and whitespace layout
  differs     one or more substantive sections differ (listed)

Records only in Virus or only in Nucleotide are listed with LOCUS division,
length and DEFINITION.

Example (from bash/):
  python3 ../py/compare_Nucleotide_Virus.py \\
      --dir ../vle_genbank_rce/big_gb_records \\
      --out ../vle_genbank_rce/compare_Nucleotide_Virus.txt
"""
import argparse, glob, os, re, sys
from collections import Counter, defaultdict

# Top-level keywords that start a section in a GenBank flat file
SECTION_RE = re.compile(r"^([A-Z][A-Z ]{0,10}[A-Z])(\s|$)")

def read_records(fn):
    """Yield record text (without the // line) from a GenBank flat file."""
    lines = []
    with open(fn) as f:
        for line in f:
            if line.startswith("//"):
                if any(l.strip() for l in lines):
                    yield "".join(lines)
                lines = []
            else:
                lines.append(line)
    if any(l.strip() for l in lines):
        sys.stderr.write(f"WARNING: {fn}: trailing incomplete record ignored\n")

def parse(text):
    """Return dict of section name -> normalized text, plus derived fields."""
    secs = defaultdict(list)
    cur = None
    refn = 0
    for line in text.split("\n"):
        if not line.strip():
            continue
        m = SECTION_RE.match(line) if not line.startswith(" ") else None
        if m:
            cur = m.group(1)
            if cur == "REFERENCE":
                refn += 1
                cur = f"REFERENCE{refn}"
            secs[cur].append(line[12:] if cur != "ORIGIN" else "")
        elif cur is not None:
            secs[cur].append(line)
    d = {}
    for k, v in secs.items():
        if k == "ORIGIN":
            d[k] = re.sub(r"[^a-zA-Z]", "", "".join(v)).lower()
        elif k == "FEATURES":
            d[k] = "\n".join(l.rstrip() for l in v)
        else:
            d[k] = " ".join(" ".join(v).split())
    locus = d.get("LOCUS", "").split()
    # LOCUS name len bp moltype [topology] division date
    rec = {"secs": d, "text": text.strip()}
    rec["accession"] = locus[0] if locus else "?"
    rec["version"] = d.get("VERSION", "").split()[0] if d.get("VERSION") else rec["accession"]
    rec["length"] = int(locus[1]) if len(locus) > 1 and locus[1].isdigit() else -1
    rec["date"] = locus[-1] if locus else ""
    rec["division"] = locus[-2] if len(locus) >= 2 else ""
    rec["definition"] = d.get("DEFINITION", "")
    m = re.search(r'/db_xref="taxon:(\d+)"', d.get("FEATURES", ""))
    rec["taxon"] = m.group(1) if m else ""
    return rec

def locus_wo_date(rec):
    loc = rec["secs"].get("LOCUS", "").split()
    return " ".join(loc[:-1])

def compare(n, v):
    """Return (category, list of differing section names, notes)."""
    if n["text"] == v["text"]:
        return "identical", [], []
    diffs = []
    notes = []
    if n["version"] != v["version"]:
        diffs.append("VERSION")
        notes.append(f"version N={n['version']} V={v['version']}")
    if locus_wo_date(n) != locus_wo_date(v):
        diffs.append("LOCUS")
    elif n["date"] != v["date"]:
        notes.append(f"LOCUS date N={n['date']} V={v['date']}")
    if n["secs"].get("ORIGIN", "") != v["secs"].get("ORIGIN", ""):
        diffs.append("SEQUENCE")
        notes.append(f"seq len N={len(n['secs'].get('ORIGIN',''))} V={len(v['secs'].get('ORIGIN',''))}")
    keys = sorted(set(n["secs"]) | set(v["secs"]))
    for k in keys:
        if k in ("LOCUS", "ORIGIN", "VERSION"):
            continue
        a = n["secs"].get(k)
        b = v["secs"].get(k)
        if a != b:
            if a is None:
                diffs.append(k + "(V only)")
            elif b is None:
                diffs.append(k + "(N only)")
            else:
                diffs.append(k)
    if diffs:
        return "differs", diffs, notes
    return "same", [], notes

def load(files):
    """Return dict accession -> rec, and dict accession -> source file taxid."""
    recs = {}
    taxid_of = defaultdict(set)
    dups = 0
    for fn in files:
        taxid = os.path.basename(fn).split("_", 1)[1].rsplit(".", 1)[0]
        for text in read_records(fn):
            r = parse(text)
            acc = r["accession"]
            taxid_of[acc].add(taxid)
            if acc in recs:
                dups += 1
                continue
            recs[acc] = r
    return recs, taxid_of, dups

def first_line_diff(a, b):
    al = a.split("\n")
    bl = b.split("\n")
    for i in range(max(len(al), len(bl))):
        x = al[i] if i < len(al) else "<none>"
        y = bl[i] if i < len(bl) else "<none>"
        if x != y:
            return x.strip(), y.strip()
    return "", ""

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default="../vle_genbank_rce/big_gb_records")
    ap.add_argument("--out", default="../vle_genbank_rce/compare_Nucleotide_Virus.txt")
    ap.add_argument("--maxshow", type=int, default=0,
                    help="Max detail lines per list (0 = all)")
    args = ap.parse_args()

    nfiles = sorted(glob.glob(os.path.join(args.dir, "Nucleotide_*.gb")))
    vfiles = sorted(glob.glob(os.path.join(args.dir, "Virus_*.gb")))
    if not nfiles or not vfiles:
        sys.exit(f"ERROR: no Nucleotide_*.gb / Virus_*.gb in {args.dir}")
    N, Ntax, Ndup = load(nfiles)
    V, Vtax, Vdup = load(vfiles)

    both = sorted(set(N) & set(V))
    nonly = sorted(set(N) - set(V))
    vonly = sorted(set(V) - set(N))

    cat = {}
    detail = {}
    for acc in both:
        c, diffs, notes = compare(N[acc], V[acc])
        cat[acc] = c
        detail[acc] = (diffs, notes)
    ncat = Counter(cat.values())
    sec_counts = Counter(s for acc in both for s in detail[acc][0])

    out = open(args.out, "w")
    def p(s=""):
        out.write(s + "\n")
        out.flush()

    def lim(lst):
        return lst if args.maxshow <= 0 else lst[:args.maxshow]

    p("Comparison of NCBI Virus vs. Nucleotide GenBank records")
    p(f"Directory: {args.dir}")
    p()
    p("Categories for accessions present in both:")
    p("  identical  full record text identical")
    p("  same       identical after ignoring LOCUS date and whitespace layout")
    p("  differs    substantive difference in one or more sections")
    p()
    p("SUMMARY")
    p("=======")
    p(f"Nucleotide records   {len(N):7d}  ({Ndup} duplicate accessions across taxid files)")
    p(f"Virus records        {len(V):7d}  ({Vdup} duplicate accessions across taxid files)")
    p(f"In both              {len(both):7d}")
    p(f"  identical          {ncat['identical']:7d}")
    p(f"  same               {ncat['same']:7d}")
    p(f"  differs            {ncat['differs']:7d}")
    p(f"Nucleotide only      {len(nonly):7d}")
    p(f"Virus only           {len(vonly):7d}")
    p()

    # Per taxid file pair
    taxids = sorted({os.path.basename(f).split("_", 1)[1].rsplit(".", 1)[0] for f in nfiles + vfiles},
                    key=lambda x: int(x) if x.isdigit() else 0)
    p("PER TAXID FILE PAIR")
    p("===================")
    p(f"{'taxid':>8} {'N':>6} {'V':>6} {'both':>6} {'ident':>6} {'same':>6} {'differ':>6} {'N_only':>6} {'V_only':>6} {'V_elsewhere':>11}")
    for t in taxids:
        na = {a for a, ts in Ntax.items() if t in ts}
        va = {a for a, ts in Vtax.items() if t in ts}
        b = na & va
        c = Counter(cat[a] for a in b)
        n_only = na - va
        # N-only in this taxid but present in Virus under another taxid file
        elsewhere = sum(1 for a in n_only if a in V)
        p(f"{t:>8} {len(na):6d} {len(va):6d} {len(b):6d} {c['identical']:6d} {c['same']:6d} "
          f"{c['differs']:6d} {len(n_only):6d} {len(va - na):6d} {elsewhere:11d}")
    p()

    p("SECTIONS DIFFERING (count of 'differs' records)")
    p("===============================================")
    for s, k in sec_counts.most_common():
        p(f"{k:7d}  {s}")
    if not sec_counts:
        p("  (none)")
    p()

    # Notes about 'same' records (e.g. LOCUS date)
    same_notes = Counter()
    for acc in both:
        if cat[acc] == "same":
            for nt in detail[acc][1]:
                same_notes[nt.split(" N=")[0]] += 1
    p("NON-SUBSTANTIVE DIFFERENCES ('same' records)")
    p("============================================")
    for s, k in same_notes.most_common():
        p(f"{k:7d}  {s}")
    nlayout = sum(1 for a in both if cat[a] == "same" and not detail[a][1])
    p(f"{nlayout:7d}  whitespace/layout only")
    p()

    p("DIFFERS DETAIL")
    p("==============")
    p("accession\ttaxids\tN_length\tV_length\tsections\tnotes\tdefinition")
    for acc in lim([a for a in both if cat[a] == "differs"]):
        n, v = N[acc], V[acc]
        diffs, notes = detail[acc]
        p(f"{acc}\t{','.join(sorted(Ntax[acc] | Vtax[acc]))}\t{n['length']}\t{v['length']}\t"
          f"{','.join(diffs)}\t{'; '.join(notes)}\t{n['definition']}")
        for s in diffs:
            key = s.split("(")[0]
            if key in ("SEQUENCE", "VERSION") or "(" in s:
                continue
            if key == "LOCUS":
                a, b = n["secs"].get("LOCUS", ""), v["secs"].get("LOCUS", "")
            elif key == "FEATURES":
                a, b = first_line_diff(n["secs"]["FEATURES"], v["secs"]["FEATURES"])
            else:
                a, b = n["secs"].get(key, ""), v["secs"].get(key, "")
            p(f"    {key} N: {a[:200]}")
            p(f"    {key} V: {b[:200]}")
    p()

    def only_list(title, accs, R, tax):
        p(title)
        p("=" * len(title))
        divs = Counter(R[a]["division"] for a in accs)
        p("By LOCUS division: " + ", ".join(f"{d}={k}" for d, k in divs.most_common()))
        orgs = Counter(R[a]["secs"].get("SOURCE", "") for a in accs)
        p("Top SOURCE organisms:")
        for o, k in orgs.most_common(20):
            p(f"  {k:6d}  {o}")
        p("accession\ttaxids\tdivision\tlength\tLOCUS_date\tdefinition")
        for a in lim(accs):
            r = R[a]
            p(f"{r['version']}\t{','.join(sorted(tax[a]))}\t{r['division']}\t{r['length']}\t{r['date']}\t{r['definition']}")
        p()

    only_list("NUCLEOTIDE ONLY", nonly, N, Ntax)
    only_list("VIRUS ONLY", vonly, V, Vtax)

    p("SAME (identical after normalization) accessions")
    p("===============================================")
    for acc in lim([a for a in both if cat[a] == "same"]):
        p(f"{acc}\t{'; '.join(detail[acc][1])}")
    p()
    out.close()

    sys.stderr.write(f"N={len(N)} V={len(V)} both={len(both)} identical={ncat['identical']} "
                     f"same={ncat['same']} differs={ncat['differs']} N_only={len(nonly)} V_only={len(vonly)}\n")
    sys.stderr.write(f"Report: {args.out}\n")

if __name__ == "__main__":
    main()
