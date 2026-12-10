#!/usr/bin/env python3
"""Download NCBI flat-file records for a list of accessions, filtered by sequence length.

  Nucleotide, Virus: nuccore GenBank flat file (rettype=gb), conventional extension .gb
  Protein:           protein GenPept flat file (rettype=gp), conventional extension .gp

Lengths come from esummary (slen: bp for nucleotide, aa for protein). Records with
length < --minlen or > --maxlen are skipped, as are accessions esummary cannot find.

The output file is written directly (watch with grep -c '^//'). Rerun resumes: a
trailing incomplete record is truncated, and accessions already present (VERSION lines)
are skipped.

Set NCBI_API_KEY in the environment for a higher request rate.

Example (from bash/):
  python3 ../py/gb_ncbi_download_records.py --db Nucleotide \\
      --accs ../vle_genbank_rce/accessions/Nucleotide_185752.accs \\
      --out ../big_gb_records/Nucleotide_185752.gb
"""
import argparse, json, os, sys, time, urllib.parse, urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
API_KEY = os.environ.get("NCBI_API_KEY", "")
RATE = 9.0 if API_KEY else 2.8  # requests/sec
ESUMMARY_PAGE = 500  # max UIDs per esummary request with JSON output
EFETCH_PAGE = 200
DB_MAP = {"nucleotide": "Nucleotide", "protein": "Protein", "virus": "Virus"}
ENTREZ_DB = {"Nucleotide": "nuccore", "Virus": "nuccore", "Protein": "protein"}
RETTYPE = {"nuccore": "gb", "protein": "gp"}

_last = [0.0]

def throttle():
    wait = _last[0] + 1.0 / RATE - time.time()
    if wait > 0:
        time.sleep(wait)
    _last[0] = time.time()

def eutil(util, params, tries=8):
    params = dict(params, tool="rce_download_records")
    if API_KEY:
        params["api_key"] = API_KEY
    data = urllib.parse.urlencode(params).encode()
    for t in range(tries):
        throttle()
        try:
            with urllib.request.urlopen(EUTILS + util, data=data, timeout=600) as r:
                return r.read()
        except Exception as e:
            sys.stderr.write(f"  {util} attempt {t+1} failed: {e}\n")
            time.sleep(min(60, 2 ** t))
    sys.exit(f"ERROR: {util} failed after {tries} tries")

def get_lengths(edb, accs):
    lens = {}
    for i in range(0, len(accs), ESUMMARY_PAGE):
        chunk = accs[i:i + ESUMMARY_PAGE]
        js = json.loads(eutil("esummary.fcgi", {"db": edb, "id": ",".join(chunk), "retmode": "json"}))
        r = js.get("result")
        if r is None:
            sys.exit(f"ERROR: esummary: {js.get('error', js)}")
        for uid in r.get("uids", []):
            d = r[uid]
            lens[d.get("accessionversion", "")] = int(d.get("slen", 0))
    return lens

def resume(fn):
    """Truncate fn after its last complete record; return set of VERSIONs present."""
    done = set()
    if not os.path.exists(fn):
        return done
    with open(fn, "rb") as f:
        data = f.read()
    k = data.rfind(b"\n//\n")
    if k < 0:
        end = 3 if data.startswith(b"//\n") else 0
    else:
        end = k + 4
    if end != len(data):
        with open(fn, "r+b") as f:
            f.truncate(end)
        data = data[:end]
    for line in data.split(b"\n"):
        if line.startswith(b"VERSION "):
            toks = line.split()
            if len(toks) >= 2:
                done.add(toks[1].decode())
    return done

def fetch(edb, batch):
    for t in range(5):
        txt = eutil("efetch.fcgi", {"db": edb, "id": ",".join(batch),
                                    "rettype": RETTYPE[edb], "retmode": "text"})
        n = txt.count(b"\n//\n") + (1 if txt.startswith(b"//\n") else 0)
        if n == len(batch) and txt.rstrip().endswith(b"//"):
            return txt, n
        sys.stderr.write(f"  efetch got {n}/{len(batch)} records, retry {t+1}\n")
        time.sleep(5)
    return None, 0

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", required=True, type=lambda s: DB_MAP.get(s.lower(), s),
                    choices=list(DB_MAP.values()), help="Nucleotide, Protein or Virus (case-insensitive)")
    ap.add_argument("--accs", required=True, help="Accessions, one per line")
    ap.add_argument("--out", required=True, help="Output flat file (.gb or .gp)")
    ap.add_argument("--minlen", type=int, default=100, help="Skip records shorter than this (default 100)")
    ap.add_argument("--maxlen", type=int, default=10000, help="Skip records longer than this (default 10000)")
    args = ap.parse_args()

    edb = ENTREZ_DB[args.db]
    accs = list(dict.fromkeys(l.strip() for l in open(args.accs) if l.strip()))
    tag = os.path.basename(args.out)
    if not accs:
        open(args.out, "w").close()
        sys.stderr.write(f"{tag}: 0 accessions\n")
        return

    lens = get_lengths(edb, accs)
    notfound = [a for a in accs if a not in lens]
    keep = [a for a in accs if a in lens and args.minlen <= lens[a] <= args.maxlen]
    nshort = sum(1 for a in accs if a in lens and lens[a] < args.minlen)
    nlong = sum(1 for a in accs if a in lens and lens[a] > args.maxlen)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    done = resume(args.out)
    todo = [a for a in keep if a not in done]
    sys.stderr.write(f"{tag}: {len(accs)} accessions, {len(notfound)} not found, "
                     f"{nshort} < {args.minlen}, {nlong} > {args.maxlen}, "
                     f"{len(keep)} to keep, {len(keep) - len(todo)} already done\n")

    nrec, nfail = 0, 0
    with open(args.out, "ab") as out:
        for i in range(0, len(todo), EFETCH_PAGE):
            batch = todo[i:i + EFETCH_PAGE]
            txt, n = fetch(edb, batch)
            if txt is None:
                nfail += len(batch)
                sys.stderr.write(f"  WARNING batch of {len(batch)} failed, first {batch[0]}\n")
                continue
            out.write(txt if txt.endswith(b"\n") else txt + b"\n")
            out.flush()
            nrec += n
            sys.stderr.write(f"  {len(keep) - len(todo) + nrec}/{len(keep)}\n")

    total = len(keep) - len(todo) + nrec
    msg = (f"{tag}: {total}/{len(keep)} records written "
           f"(excluded {nshort} short, {nlong} long, {len(notfound)} not found)")
    if nfail:
        msg = "WARNING " + msg + f", {nfail} failed (rerun to retry)"
    sys.stderr.write(msg + "\n")

if __name__ == "__main__":
    main()
