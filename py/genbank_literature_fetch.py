#!/usr/bin/env python3
"""Resolve papers in literature.tsv (from genbank_literature.py) to
PMID / DOI / PMCID and download open-access PDFs.

Usage: genbank_literature_fetch.py literature.tsv outdir

Metadata:  Europe PMC REST search (PMID, DOI, or title), CrossRef title
           search as fallback for "journal" citations.
PDFs:      PMC Open Access dataset on AWS S3 (pmc-oa-opendata, public,
           no login). If env UNPAYWALL_EMAIL is set, DOIs without a PMC PDF
           are also tried via Unpaywall best_oa_location (publisher sites
           often refuse scripted downloads; failures are recorded).

Outputs in outdir:
  literature_papers.tsv    one row per unique reference
  literature_resolved.tsv  LOCUS joined to literature_papers columns
  literature_todo.tsv      papers with no PDF (for Zotero / manual)
  pdfs/                    downloaded PDFs (PMCnnn.pdf or doi_xxx.pdf)
Re-running skips PDFs already on disk.
"""

import difflib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

UA = 'rce-literature-fetch/1.0'
EPMC = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search'
S3 = 'https://pmc-oa-opendata.s3.amazonaws.com/'
UNPAYWALL_EMAIL = os.environ.get('UNPAYWALL_EMAIL', '')

COLS = ['resource', 'accession', 'pmid', 'doi', 'pmcid', 'title',
        'match', 'pdf_source', 'pdf_file', 'status']


def http_get(url, binary=False, timeout=60, tries=3):
    last = ''
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': UA})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                data = r.read()
            time.sleep(0.15)
            return data if binary else data.decode('utf-8', 'replace'), ''
        except urllib.error.HTTPError as e:
            last = 'HTTP%d' % e.code
            if e.code in (403, 404, 410):
                break
        except Exception as e:
            last = type(e).__name__
        time.sleep(2 * (i + 1))
    return None, last


def get_json(url):
    s, err = http_get(url)
    if s is None:
        return None
    try:
        return json.loads(s)
    except ValueError:
        return None


def norm_title(t):
    t = re.sub(r'<[^>]+>', ' ', t or '')
    return ' '.join(re.sub(r'[^a-z0-9]+', ' ', t.lower()).split())


def similar(a, b):
    a, b = norm_title(a), norm_title(b)
    if not a or not b:
        return 0.0
    return difflib.SequenceMatcher(None, a, b).ratio()


def epmc_search(query, n=1):
    url = EPMC + '?' + urllib.parse.urlencode(
        {'query': query, 'resultType': 'core', 'format': 'json',
         'pageSize': n})
    j = get_json(url)
    if not j:
        return []
    return j.get('resultList', {}).get('result', [])


def from_epmc(r):
    return {'pmid': r.get('pmid', ''), 'doi': r.get('doi', ''),
            'pmcid': r.get('pmcid', ''), 'title': r.get('title', '')}


def resolve(resource, acc):
    """Returns (dict pmid/doi/pmcid/title, match)."""
    if resource == 'PUBMED':
        rs = epmc_search('EXT_ID:%s AND SRC:MED' % acc)
        if rs:
            return from_epmc(rs[0]), 'epmc_pmid'
        return {'pmid': acc}, 'none'
    if resource == 'doi':
        rs = epmc_search('DOI:"%s"' % acc)
        if rs:
            d = from_epmc(rs[0])
            d['doi'] = d['doi'] or acc
            return d, 'epmc_doi'
        return {'doi': acc}, 'none'
    if resource == 'journal':
        title = acc.split(' | ')[0] if ' | ' in acc else ''
        if not title:
            return {}, 'none'
        words = norm_title(title)
        best, bs = None, 0.0
        for r in epmc_search('TITLE:"%s"' % words, 3):
            s = similar(title, r.get('title', ''))
            if s > bs:
                best, bs = r, s
        if best is not None and bs >= 0.9:
            return from_epmc(best), 'epmc_title:%.2f' % bs
        url = 'https://api.crossref.org/works?' + urllib.parse.urlencode(
            {'query.bibliographic': title, 'rows': 3})
        j = get_json(url)
        cbest, cs = None, 0.0
        for it in (j or {}).get('message', {}).get('items', []):
            t = (it.get('title') or [''])[0]
            s = similar(title, t)
            if s > cs:
                cbest, cs = it, s
        if cbest is not None and cs >= 0.9:
            doi = cbest.get('DOI', '')
            d = {'doi': doi, 'title': (cbest.get('title') or [''])[0]}
            rs = epmc_search('DOI:"%s"' % doi)
            if rs:
                d = from_epmc(rs[0])
                d['doi'] = d['doi'] or doi
            return d, 'crossref_title:%.2f' % cs
        return {'title': title}, 'none'
    return {}, 'none'


def is_pdf(data):
    return data is not None and data[:5] == b'%PDF-'


def s3_pdf_key(pmcid):
    url = S3 + '?' + urllib.parse.urlencode(
        {'list-type': 2, 'prefix': pmcid + '.'})
    s, err = http_get(url)
    if s is None:
        return ''
    keys = re.findall(r'<Key>([^<]+\.pdf)</Key>', s)
    if not keys:
        return ''

    def ver(k):
        m = re.match(r'PMC\d+\.(\d+)/', k)
        return int(m.group(1)) if m else 0
    return max(keys, key=ver)


def safe_name(doi):
    return 'doi_' + re.sub(r'[^A-Za-z0-9._-]+', '_', doi)[:150]


def get_pdf(d, pdfdir, done):
    """Returns (pdf_source, pdf_file, status)."""
    pmcid, doi = d.get('pmcid', ''), d.get('doi', '')
    cands = []
    if pmcid:
        cands.append(('pmc_s3', pmcid + '.pdf'))
    if doi:
        cands.append(('unpaywall', safe_name(doi) + '.pdf'))
    for src, fn in cands:
        if fn in done:
            return done[fn][0], fn, 'ok_dup'
        if os.path.exists(os.path.join(pdfdir, fn)):
            done[fn] = (src,)
            return src, fn, 'ok_cached'
    status = []
    if pmcid:
        key = s3_pdf_key(pmcid)
        if key:
            data, err = http_get(S3 + key, binary=True, timeout=180)
            if is_pdf(data):
                fn = pmcid + '.pdf'
                with open(os.path.join(pdfdir, fn), 'wb') as f:
                    f.write(data)
                done[fn] = ('pmc_s3',)
                return 'pmc_s3', fn, 'ok'
            status.append('pmc_s3_fail:' + (err or 'notpdf'))
        else:
            status.append('pmc_not_oa')
    if doi and UNPAYWALL_EMAIL:
        j = get_json('https://api.unpaywall.org/v2/%s?email=%s' % (
            urllib.parse.quote(doi), urllib.parse.quote(UNPAYWALL_EMAIL)))
        locs = []
        if j:
            b = j.get('best_oa_location') or {}
            locs = [b] + [l for l in (j.get('oa_locations') or [])
                          if l is not b]
        urls = []
        for l in locs:
            u = (l or {}).get('url_for_pdf')
            if u and u not in urls:
                urls.append(u)
        if not urls:
            status.append('unpaywall_no_oa' if j else 'unpaywall_err')
        for u in urls[:3]:
            data, err = http_get(u, binary=True, timeout=120, tries=1)
            if is_pdf(data):
                fn = safe_name(doi) + '.pdf'
                with open(os.path.join(pdfdir, fn), 'wb') as f:
                    f.write(data)
                done[fn] = ('unpaywall',)
                return 'unpaywall', fn, 'ok'
            status.append('unpaywall_fail:' + (err or 'notpdf'))
    elif doi:
        status.append('unpaywall_skipped')
    if not pmcid and not doi:
        status.append('no_id')
    return '', '', ';'.join(status) or 'no_pdf'


def main():
    lit_fn, outdir = sys.argv[1:3]
    pdfdir = os.path.join(outdir, 'pdfs')
    os.makedirs(pdfdir, exist_ok=True)

    loci = {}      # (resource, acc) -> [LOCUS]
    order = []
    with open(lit_fn) as f:
        next(f)
        for line in f:
            locus, acc, res = line.rstrip('\n').split('\t')
            k = (res, acc)
            if k not in loci:
                loci[k] = []
                order.append(k)
            loci[k].append(locus)
    pri = {'PUBMED': 0, 'doi': 1, 'journal': 2, 'html': 3}
    order.sort(key=lambda k: pri.get(k[0], 9))

    papers_fn = os.path.join(outdir, 'literature_papers.tsv')
    fp = open(papers_fn, 'w')
    fp.write('\t'.join(COLS) + '\n')
    fp.flush()
    done = {}
    rows = {}
    for i, (res, acc) in enumerate(order):
        if res == 'html':
            d, match = {}, 'html'
            src, fn, st = '', '', 'html_manual'
        else:
            d, match = resolve(res, acc)
            src, fn, st = get_pdf(d, pdfdir, done)
        row = {'resource': res, 'accession': acc,
               'pmid': d.get('pmid', ''), 'doi': d.get('doi', ''),
               'pmcid': d.get('pmcid', ''),
               'title': d.get('title') or '',
               'match': match, 'pdf_source': src, 'pdf_file': fn,
               'status': st}
        for c in COLS:
            row[c] = ' '.join(str(row[c] or '').split())
        rows[(res, acc)] = row
        fp.write('\t'.join(row[c] for c in COLS) + '\n')
        fp.flush()
        sys.stderr.write('\r%d/%d %s %s %s      ' %
                         (i + 1, len(order), res, acc[:40], st[:30]))
    fp.close()
    sys.stderr.write('\n')

    with open(os.path.join(outdir, 'literature_resolved.tsv'), 'w') as f:
        f.write('LOCUS\t' + '\t'.join(COLS) + '\n')
        for k in order:
            for locus in loci[k]:
                f.write(locus + '\t' + '\t'.join(rows[k][c] for c in COLS)
                        + '\n')

    # todo: papers lacking a PDF, deduped by doi/pmid/accession
    seen_have = {r['doi'] for r in rows.values() if r['pdf_file']} | \
        {r['pmid'] for r in rows.values() if r['pdf_file']}
    seen_have.discard('')
    todo = {}
    for k in order:
        r = rows[k]
        if r['pdf_file']:
            continue
        key = r['doi'] or r['pmid'] or r['accession']
        if key in seen_have or key in todo:
            continue
        todo[key] = r
    with open(os.path.join(outdir, 'literature_todo.tsv'), 'w') as f:
        f.write('doi\tpmid\tnloci\tstatus\ttitle_or_citation\n')
        for key, r in todo.items():
            n = len(loci[(r['resource'], r['accession'])])
            f.write('%s\t%s\t%d\t%s\t%s\n' % (
                r['doi'], r['pmid'], n, r['status'],
                r['title'] or r['accession']))

    npdf = len(set(r['pdf_file'] for r in rows.values() if r['pdf_file']))
    sys.stderr.write('%d references, %d unique PDFs, %d todo\n' %
                     (len(order), npdf, len(todo)))


if __name__ == '__main__':
    main()
