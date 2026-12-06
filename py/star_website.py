#!/usr/bin/env python3
"""Build a flat HTML site for a set of naview figures.

Input is a label<TAB>sequence<TAB>dotbracket TSV plus the directories of
full SVGs and PNG thumbnails written by rce_naview for it. index.html
is a 5-column grid of thumbnails, longest sequence first. Each sequence
page wraps the full SVG with Prev, Next, Up and Home buttons (arrow keys
and Home follow them). Styling and navigation are shared with
control_website.py.
"""

from __future__ import annotations

import argparse
import html
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import control_website as cw  # noqa: E402

_ROOT = Path(__file__).resolve().parent.parent

EXTRA_STYLE = """
.thumbs.flow { margin: 0 8px 16px; }
.thumbs.flow a { aspect-ratio: 1 / 1; }
""".strip()


def _resolve(path: str) -> Path:
    p = Path(path)
    return p if p.is_absolute() else _ROOT / p


def _load(folds: Path, full_dir: Path, thumb_dir: Path) -> list[cw.Seq]:
    seqs: list[cw.Seq] = []
    stems: dict[str, str] = {}
    with folds.open("r", encoding="utf-8", newline="") as handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.rstrip("\r\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                cw._die("ERROR: %s:%d expected label, sequence, dotbracket" % (folds, line_number))
            label, seq = fields[0], fields[1]
            stem = cw._stem_from_label(label, line_number)
            if stem in stems:
                cw._die("ERROR: %s and %s both write %s.svg" % (stems[stem], label, stem))
            stems[stem] = label
            for path in (full_dir / ("%s.svg" % stem), thumb_dir / ("%s.png" % stem)):
                if not path.is_file():
                    cw._die("ERROR: missing %s" % path)
            seqs.append(cw.Seq(label, "", len(seq), stem))
    if not seqs:
        cw._die("ERROR: no records in %s" % folds)
    seqs.sort(key=lambda s: (-s.length, s.label))
    return seqs


def _build(htmldir: Path, title: str, seqs: list[cw.Seq], full_dir: Path, thumb_dir: Path) -> None:
    htmldir.mkdir(parents=True, exist_ok=True)
    cw._clear_html(htmldir)
    hrefs = [cw._sequence_page(s.stem) for s in seqs]

    cells = []
    for seq in seqs:
        src = cw._svg_src(thumb_dir / ("%s.png" % seq.stem), htmldir)
        cells.append(
            '%s<img src="%s" alt="%s"></a>'
            % (
                cw._thumb_open(cw._sequence_page(seq.stem), title="%s (%d nt)" % (seq.label, seq.length)),
                html.escape(src, quote=True),
                html.escape(seq.label),
            )
        )
    index_body = "\n".join(
        [
            "<style>\n%s\n</style>" % EXTRA_STYLE,
            '<div class="head">',
            cw._page_nav(None, None, None, home_href=None, down_href=hrefs[0]),
            "<h1>%s</h1>" % html.escape(title),
            "</div>",
            '<div class="thumbs flow">%s</div>' % "".join(cells),
        ]
    )
    cw._write_html(htmldir, "index.html", cw._document(title, index_body))

    for i, seq in enumerate(seqs):
        prev_href, next_href = cw._neighbors(hrefs, i)
        src = cw._svg_src(full_dir / ("%s.svg" % seq.stem), htmldir)
        heading = "%s (%d nt, %d of %d)" % (seq.label, seq.length, i + 1, len(seqs))
        body = "\n".join(
            [
                '<div class="head">',
                cw._page_nav("index.html", prev_href, next_href),
                "<h1>%s</h1>" % html.escape(heading),
                "</div>",
                '<div class="view">',
                '<img src="%s" alt="%s">' % (html.escape(src, quote=True), html.escape(seq.label)),
                "</div>",
            ]
        )
        cw._write_html(htmldir, hrefs[i], cw._document(seq.label, body, body_class="svg"))


def main() -> None:
    parser = argparse.ArgumentParser(description="Build a flat naview HTML site.")
    parser.add_argument("--folds", required=True, help="label, sequence, dotbracket TSV")
    parser.add_argument("--full", required=True, help="directory of full SVGs")
    parser.add_argument("--thumbs", required=True, help="directory of PNG thumbnails")
    parser.add_argument("--out", required=True, help="output site directory")
    parser.add_argument("--title", default="Structures")
    args = parser.parse_args()
    folds = _resolve(args.folds)
    if not folds.is_file():
        cw._die("ERROR: missing %s" % folds)
    full_dir = _resolve(args.full)
    thumb_dir = _resolve(args.thumbs)
    htmldir = _resolve(args.out)
    seqs = _load(folds, full_dir, thumb_dir)
    _build(htmldir, args.title, seqs, full_dir, thumb_dir)
    sys.stdout.write("wrote %d sequence pages to %s\n" % (len(seqs), htmldir))


if __name__ == "__main__":
    main()
