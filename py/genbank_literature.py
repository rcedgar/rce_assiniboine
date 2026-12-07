#!/usr/bin/env python3
"""Extract literature references (PUBMED, doi, html, journal) from GenBank
flat-file records whose VERSION is in an accession list.

Usage: genbank_literature.py download.gb accs.txt out.tsv

Output TSV columns: LOCUS  accession  resource
  LOCUS     = GenBank LOCUS name of the record
  accession = PubMed ID, DOI, URL, or citation text
  resource  = PUBMED | doi | html | journal
"journal" rows are published references (not "Submitted"/"Unpublished")
that have neither a PUBMED ID nor a DOI; they need lookup by title/citation.
"""

import re
import sys

DOI_RE = re.compile(r'\b(10\.\d{4,9}/[^\s"<>]+)', re.I)
URL_RE = re.compile(r'(https?://[^\s"<>]+)', re.I)


def clean(s):
    return s.rstrip('.,;)]')


def parse_refs(lines):
    """lines = one record's lines. Yields dict per REFERENCE block with
    field -> joined text."""
    ref = None
    field = None
    for line in lines:
        if line.startswith('REFERENCE'):
            if ref is not None:
                yield ref
            ref = {}
            field = None
            continue
        if ref is None:
            continue
        if line[:1] not in (' ', ''):
            # new top-level keyword ends the reference section
            yield ref
            ref = None
            continue
        key = line[:12].strip()
        text = line[12:].strip()
        if key:
            field = key
            ref[field] = text
        elif field is not None:
            sep = '' if ref[field].endswith(('/', '-')) else ' '
            ref[field] += sep + text
    if ref is not None:
        yield ref


def main():
    gb_fn, accs_fn, out_fn = sys.argv[1:4]
    accs = set()
    for line in open(accs_fn):
        a = line.strip()
        if a:
            accs.add(a)
            accs.add(a.split('.')[0])

    fout = open(out_fn, 'w')
    fout.write('LOCUS\taccession\tresource\n')
    nrec = nhit = nlit = 0
    found = set()

    def do_record(rec):
        nonlocal nhit, nlit
        locus = None
        version = None
        for line in rec:
            if line.startswith('LOCUS'):
                locus = line.split()[1]
            elif line.startswith('VERSION'):
                f = line.split()
                if len(f) > 1:
                    version = f[1]
                break
        if version not in accs and (version or '').split('.')[0] not in accs:
            return
        nhit += 1
        found.add(version)
        rows = []
        seen = set()

        def add(acc, res):
            if (acc, res) not in seen:
                seen.add((acc, res))
                rows.append((acc, res))

        for ref in parse_refs(rec):
            journal = ref.get('JOURNAL', '')
            published = not journal.startswith(('Submitted', 'Unpublished'))
            pm = ref.get('PUBMED', '').strip()
            if pm:
                add(pm, 'PUBMED')
            dois = []
            for fld in ('REMARK', 'JOURNAL'):
                for m in DOI_RE.finditer(ref.get(fld, '')):
                    dois.append(clean(m.group(1)))
            for d in dois:
                add(d, 'doi')
            if published:
                for fld in ('REMARK', 'JOURNAL'):
                    for m in URL_RE.finditer(ref.get(fld, '')):
                        u = clean(m.group(1))
                        if 'doi.org/' in u.lower():
                            continue  # already captured as doi
                        add(u, 'html')
                if not pm and not dois and journal:
                    title = ref.get('TITLE', '').strip()
                    cit = journal if not title else title + ' | ' + journal
                    add(cit.replace('\t', ' '), 'journal')
        for acc, res in rows:
            fout.write('%s\t%s\t%s\n' % (locus, acc, res))
        if rows:
            nlit += 1

    rec = []
    with open(gb_fn) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('//'):
                nrec += 1
                do_record(rec)
                rec = []
            else:
                rec.append(line)
    if rec:
        do_record(rec)
    fout.close()
    missing = [a for a in open(accs_fn).read().split() if a not in found]
    sys.stderr.write('%d records, %d in accs, %d with literature, '
                     '%d accs not found in gb\n'
                     % (nrec, nhit, nlit, len(missing)))


if __name__ == '__main__':
    main()
