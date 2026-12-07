#!/usr/bin/env python3
"""Extract a subset of GenBank flat-file records by accession.

Usage: gb_subset.py RECORDS.gb ACCS.txt > subset.gb

ACCS.txt has one accession per line, with or without version (e.g. BK014419.1
or BK014419). A versioned accession matches the record's VERSION line; an
unversioned one matches the ACCESSION line. Matching records are written to
stdout; found / missing counts go to stderr.
"""

import sys


def read_accs(fn):
    accs = set()
    with open(fn) as f:
        for line in f:
            a = line.strip()
            if a:
                accs.add(a)
    return accs


def iter_records(fn):
    """Yield (lines, keys) for each record; keys = accession and acc.version."""
    lines = []
    keys = set()
    with open(fn) as f:
        for line in f:
            lines.append(line)
            if line.startswith("ACCESSION"):
                fields = line.split()
                if len(fields) > 1:
                    keys.add(fields[1])
            elif line.startswith("VERSION"):
                fields = line.split()
                if len(fields) > 1:
                    keys.add(fields[1])
            elif line.startswith("//"):
                yield lines, keys
                lines = []
                keys = set()
    if any(l.strip() for l in lines):
        yield lines, keys


def main():
    if len(sys.argv) != 3:
        sys.stderr.write("Usage: gb_subset.py RECORDS.gb ACCS.txt > subset.gb\n")
        sys.exit(1)
    gb_fn, accs_fn = sys.argv[1], sys.argv[2]
    accs = read_accs(accs_fn)
    found = set()
    out = sys.stdout
    for lines, keys in iter_records(gb_fn):
        hits = keys & accs
        if not hits:
            continue
        new = hits - found
        if not new:
            continue  # duplicate record already written
        found |= hits
        out.writelines(lines)
    missing = len(accs) - len(found)
    sys.stderr.write("%d accessions, %d found, %d missing\n"
                     % (len(accs), len(found), missing))


if __name__ == "__main__":
    main()
