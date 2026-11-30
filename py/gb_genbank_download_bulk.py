#!/usr/bin/env python3
# Download GenBank flat-file records for a list of nucleotide accessions via NCBI E-utilities.
# Records longer than MAX_LEN are skipped.
# Usage: download_genbank.py accessions.txt outdir [--summary-only]
# Resumable: completed batches (outdir/batch_NNNNN.gb) are skipped on rerun.
import sys, os, json, time, threading, urllib.request, urllib.parse
from concurrent.futures import ThreadPoolExecutor

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
API_KEY = os.environ.get("NCBI_API_KEY", "")
RATE = 9.0 if API_KEY else 2.8   # requests/sec
MAX_RECS = 200
MAX_BP = 20_000_000
MAX_LEN = 10_000   # skip records longer than this

_lock = threading.Lock()
_last = [0.0]

def throttle():
    with _lock:
        wait = _last[0] + 1.0 / RATE - time.time()
        if wait > 0:
            time.sleep(wait)
        _last[0] = time.time()

def post(util, params, tries=8):
    params = dict(params, tool="rce_genbank_dl")
    if API_KEY:
        params["api_key"] = API_KEY
    data = urllib.parse.urlencode(params).encode()
    for t in range(tries):
        throttle()
        try:
            with urllib.request.urlopen(EUTILS + util, data=data, timeout=600) as r:
                return r.read()
        except Exception as e:
            sys.stderr.write(f"{util} attempt {t+1} failed: {e}\n")
            time.sleep(min(60, 2 ** t))
    raise RuntimeError(f"{util} failed after {tries} tries")

def get_lengths(accs, fn):
    done = {}
    if os.path.exists(fn):
        for line in open(fn):
            a, n = line.rstrip("\n").split("\t")
            done[a] = int(n)
    todo = [a for a in accs if a not in done]
    chunks = [todo[i:i+400] for i in range(0, len(todo), 400)]
    def job(chunk):
        js = json.loads(post("esummary.fcgi", {"db": "nuccore", "id": ",".join(chunk), "retmode": "json"}))
        res = js.get("result", {})
        out = {}
        for uid in res.get("uids", []):
            d = res[uid]
            out[d.get("accessionversion", "")] = int(d.get("slen", 0))
        return chunk, out
    with open(fn, "a") as f, ThreadPoolExecutor(3) as ex:
        for i, (chunk, out) in enumerate(ex.map(job, chunks)):
            for a in chunk:
                n = out.get(a, -1)   # -1 = not found by esummary
                done[a] = n
                f.write(f"{a}\t{n}\n")
            f.flush()
            if i % 20 == 0:
                sys.stderr.write(f"esummary {i+1}/{len(chunks)}\n")
    return done

def make_batches(accs, lens):
    batches, cur, bp = [], [], 0
    for a in sorted(accs, key=lambda a: lens.get(a, 0)):
        n = max(lens.get(a, 0), 0)
        if cur and (len(cur) >= MAX_RECS or bp + n > MAX_BP):
            batches.append(cur); cur, bp = [], 0
        cur.append(a); bp += n
    if cur:
        batches.append(cur)
    return batches

def fetch_batch(args):
    idx, batch, outdir = args
    fn = os.path.join(outdir, f"batch_{idx:05d}.gb")
    if os.path.exists(fn):
        return idx, len(batch), "skip"
    for t in range(5):
        txt = post("efetch.fcgi", {"db": "nuccore", "id": ",".join(batch), "rettype": "gb", "retmode": "text"})
        n = txt.count(b"\nLOCUS ") + (1 if txt.startswith(b"LOCUS ") else 0)
        if n == len(batch) and txt.rstrip().endswith(b"//"):
            with open(fn + ".tmp", "wb") as f:
                f.write(txt)
            os.replace(fn + ".tmp", fn)
            return idx, n, "ok"
        sys.stderr.write(f"batch {idx}: got {n}/{len(batch)} records, retry {t+1}\n")
        time.sleep(5)
    # write whatever we got, record shortfall
    with open(fn + ".partial", "wb") as f:
        f.write(txt)
    return idx, n, "partial"

def main():
    accfn, outdir = sys.argv[1], sys.argv[2]
    accs = list(dict.fromkeys(l.strip() for l in open(accfn) if l.strip()))
    lens = get_lengths(accs, os.path.join(outdir, "lengths.tsv"))
    tot = sum(max(n, 0) for n in lens.values())
    missing = [a for a in accs if lens.get(a, -1) < 0]
    sys.stderr.write(f"{len(accs)} accessions, {tot/1e9:.2f} Gbp, {len(missing)} not found by esummary\n")
    if "--summary-only" in sys.argv:
        return
    keep = [a for a in accs if 0 < lens.get(a, -1) <= MAX_LEN]
    sys.stderr.write(f"{len(keep)} accessions with length <= {MAX_LEN}\n")
    batches = make_batches(keep, lens)
    with open(os.path.join(outdir, "batches.tsv"), "w") as f:
        for i, b in enumerate(batches):
            for a in b:
                f.write(f"{i}\t{a}\n")
    sys.stderr.write(f"{len(batches)} batches\n")
    t0, nrec = time.time(), 0
    with ThreadPoolExecutor(3) as ex, open(os.path.join(outdir, "fetch.log"), "a") as log:
        for k, (idx, n, st) in enumerate(ex.map(fetch_batch, [(i, b, outdir) for i, b in enumerate(batches)])):
            nrec += n
            log.write(f"{idx}\t{n}\t{st}\n"); log.flush()
            if k % 10 == 0:
                sys.stderr.write(f"batch {k+1}/{len(batches)} records {nrec} elapsed {time.time()-t0:.0f}s\n")
    sys.stderr.write("done\n")

if __name__ == "__main__":
    main()
