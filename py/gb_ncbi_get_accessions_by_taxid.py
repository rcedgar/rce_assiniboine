#!/usr/bin/env python3
"""Download all accessions for one or more NCBI TaxIDs from Nucleotide, Protein or Virus.

  Nucleotide, Protein: E-utilities esearch txid<TAXID>[Organism:exp] (includes descendant
                       taxa), then esummary accessionversion in pages
                       (efetch rettype=acc silently omits PDB chains, so not used).
  Virus:               NCBI Datasets v2 virus/taxon/<TAXID>/dataset_report (NCBI Virus
                       nucleotide records, includes descendant taxa).

Output: one accession.version per line in OUTDIR/DATABASE_TAXID.accs (written directly,
so progress can be watched with wc -l).

TaxIDs come from --taxid (repeatable) and/or --taxid_file. In the file, the TaxID is the
last all-digit whitespace-separated token on each line (before any '#' comment); header
and lines without a TaxID are skipped. This tolerates rce_edit/vle_ncbi_taxids.tsv, where
separators are a mix of tabs and spaces.

Set NCBI_API_KEY in the environment for a higher request rate.

Examples (from bash/):
  python3 ../py/gb_ncbi_get_accessions_by_taxid.py --db Nucleotide \\
      --taxid_file ../rce_edit/vle_ncbi_taxids.tsv
  python3 ../py/gb_ncbi_get_accessions_by_taxid.py --db Virus --taxid 185752 --taxid 185751
"""
import argparse, json, os, sys, time, urllib.parse, urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/"
API_KEY = os.environ.get("NCBI_API_KEY", "")
RATE = 9.0 if API_KEY else 2.8  # requests/sec
ESUMMARY_PAGE = 500  # max UIDs per esummary request with JSON output
DATASETS_PAGE = 1000
DB_MAP = {"nucleotide": "Nucleotide", "protein": "Protein", "virus": "Virus"}
ENTREZ_DB = {"Nucleotide": "nuccore", "Protein": "protein"}

_last = [0.0]

def throttle():
    wait = _last[0] + 1.0 / RATE - time.time()
    if wait > 0:
        time.sleep(wait)
    _last[0] = time.time()

def http(url, data=None, headers=None, tries=8):
    for t in range(tries):
        throttle()
        try:
            req = urllib.request.Request(url, data=data, headers=headers or {})
            with urllib.request.urlopen(req, timeout=600) as r:
                return r.read()
        except Exception as e:
            sys.stderr.write(f"  request attempt {t+1} failed: {e}\n")
            time.sleep(min(60, 2 ** t))
    sys.exit(f"ERROR: request failed after {tries} tries: {url}")

def eutil(util, params):
    params = dict(params, tool="rce_get_accessions")
    if API_KEY:
        params["api_key"] = API_KEY
    return http(EUTILS + util, data=urllib.parse.urlencode(params).encode())

def entrez_accessions(db, taxid, out):
    edb = ENTREZ_DB[db]
    js = json.loads(eutil("esearch.fcgi", {"db": edb, "term": f"txid{taxid}[Organism:exp]",
                                           "usehistory": "y", "retmax": 0, "retmode": "json"}))
    res = js["esearchresult"]
    count = int(res["count"])
    if count == 0:
        return 0, 0
    webenv, qk = res["webenv"], res["querykey"]
    n = 0
    for start in range(0, count, ESUMMARY_PAGE):
        js = json.loads(eutil("esummary.fcgi", {"db": edb, "WebEnv": webenv, "query_key": qk,
                                                "retstart": start, "retmax": ESUMMARY_PAGE,
                                                "retmode": "json"}))
        if "result" not in js:
            sys.exit(f"ERROR: esummary {db} {taxid} retstart={start}: {js.get('error', js)}")
        r = js["result"]
        for uid in r.get("uids", []):
            acc = r[uid].get("accessionversion", "")
            if acc:
                out.write(acc + "\n")
                n += 1
        out.flush()
        sys.stderr.write(f"  {n}/{count}\n")
    return count, n

def virus_accessions(taxid, out):
    headers = {"Accept": "application/json"}
    if API_KEY:
        headers["api-key"] = API_KEY
    token, total, n = None, 0, 0
    while True:
        q = {"page_size": DATASETS_PAGE}
        if token:
            q["page_token"] = token
        url = f"{DATASETS}virus/taxon/{taxid}/dataset_report?" + urllib.parse.urlencode(q)
        js = json.loads(http(url, headers=headers))
        total = max(total, int(js.get("total_count", 0)))  # only on first page
        for r in js.get("reports", []):
            acc = r.get("accession", "")
            if acc:
                out.write(acc + "\n")
                n += 1
        out.flush()
        sys.stderr.write(f"  {n}/{total}\n")
        token = js.get("next_page_token")
        if not token:
            break
    return total, n

def read_taxid_file(fn):
    taxids = []
    for line in open(fn, encoding="utf-8"):
        line = line.split("#", 1)[0].strip()
        digits = [tok for tok in line.split() if tok.isdigit()]
        if digits:
            taxids.append(digits[-1])
    return taxids

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", required=True, type=lambda s: DB_MAP.get(s.lower(), s),
                    choices=list(DB_MAP.values()), help="Nucleotide, Protein or Virus (case-insensitive)")
    ap.add_argument("--taxid", action="append", default=[], help="TaxID (repeatable)")
    ap.add_argument("--taxid_file", help="File with TaxIDs (last integer token per line)")
    ap.add_argument("--outdir", default="../vle_genbank_rce/accessions",
                    help="Output directory (default: ../vle_genbank_rce/accessions, i.e. run from bash/)")
    ap.add_argument("--skip_existing", action="store_true",
                    help="Skip TaxIDs whose .accs file already exists and is non-empty")
    args = ap.parse_args()

    taxids = list(args.taxid)
    if args.taxid_file:
        taxids += read_taxid_file(args.taxid_file)
    for t in taxids:
        if not t.isdigit():
            ap.error(f"invalid TaxID '{t}'")
    taxids = list(dict.fromkeys(taxids))  # dedupe, keep order
    if not taxids:
        ap.error("no TaxIDs given (use --taxid and/or --taxid_file)")

    os.makedirs(args.outdir, exist_ok=True)
    nerr = 0
    for taxid in taxids:
        fn = os.path.join(args.outdir, f"{args.db}_{taxid}.accs")
        if args.skip_existing and os.path.exists(fn) and os.path.getsize(fn) > 0:
            sys.stderr.write(f"{args.db} {taxid}: exists, skipping {fn}\n")
            continue
        sys.stderr.write(f"{args.db} {taxid} -> {fn}\n")
        with open(fn, "w") as out:
            if args.db == "Virus":
                expected, n = virus_accessions(taxid, out)
            else:
                expected, n = entrez_accessions(args.db, taxid, out)
        msg = f"{args.db} {taxid}: {n} accessions (expected {expected})"
        if n != expected:
            msg = "WARNING " + msg
            nerr += 1
        sys.stderr.write(msg + "\n")
    if nerr:
        sys.stderr.write(f"WARNING: {nerr} TaxIDs with count mismatch\n")

if __name__ == "__main__":
    main()
