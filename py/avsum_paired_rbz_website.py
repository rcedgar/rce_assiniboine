#!/usr/bin/env python3
"""Site of circular naview drawings for sequences with a ribozyme on both strands.

prepare writes draw.tsv for rce_naview. jupiter writes one plot per sequence.
html writes the index and sequence pages.
"""

from __future__ import annotations

import argparse
import html
import math
import os
import re
import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parent.parent
_PAIRS = _ROOT / "big_avsum_thumbs" / "cmscan" / "paired_rbzs.tsv"
_VLE_SS = _ROOT / "big_output" / "controls_label_seq_ss.tsv"
_SRA_SS = _ROOT / "big_avsum_thumbs" / "dotbracket_data" / "rna_plant_sras_ROD_dotbracket.tsv"
_FASTA = (
    _ROOT
    / "big_avsum_thumbs"
    / "circuclust"
    / "avsun_plus_ROD_plant_prec90.circuclust.id90.fa"
)
_SITE = _ROOT / "big_avsum_thumbs" / "website"
_DRAW = _SITE / "draw.tsv"
_SVG_DIR = _SITE / "svg"
_JUP_DIR = _SITE / "jupiter"

# Jupiter figure is displayed 1:1 at this size.
_FIG_W = 540.0
_FIG_H = 520.0
_CX = 270.0
_CY = 255.0
_RADIUS = 118.0
_FONT = 12.0
_PLUS_IN = 1.1
_PLUS_OUT = 1.175
_MINUS_IN = 1.21
_MINUS_OUT = 1.285
_LABEL_R = 1.34
_BEND = 1.0
_HANDLE_B = 1.0
_TWOPI = 2.0 * math.pi

_HEADER = [
    "label",
    "length",
    "target+",
    "start+",
    "end+",
    "evalue+",
    "target-",
    "start-",
    "end-",
    "evalue-",
]

STYLE = """
body { margin: 0; font-family: sans-serif; background: #fff; color: #111; }
h1 { font-size: 1.25rem; font-weight: 600; margin: 0; min-width: 0; }
.head {
  display: flex;
  align-items: center;
  gap: 12px;
  margin: 16px 16px 8px;
}
nav.jump { display: flex; flex: 0 0 auto; gap: 6px; }
nav.jump a,
nav.jump span {
  font-size: 0.8rem;
  line-height: 1.2;
  padding: 2px 8px;
  border: 1px solid #888;
  border-radius: 3px;
  background: #f4f4f4;
  color: #0645ad;
  text-decoration: none;
}
nav.jump a:hover { background: #e4e4e4; }
nav.jump span {
  color: #888;
  border-color: #ccc;
  background: #eee;
  cursor: default;
}
p.crumb { margin: 0 16px 8px; }
p.crumb a { color: #0645ad; text-decoration: none; }
p.crumb a:hover { text-decoration: underline; }
.columns {
  display: flex;
  gap: 28px;
  margin: 0 16px 24px;
  align-items: flex-start;
}
.column h2 {
  margin: 0 0 8px;
  font-size: 1rem;
  font-weight: 600;
}
.thumbs {
  display: grid;
  grid-template-columns: repeat(3, 176px);
  gap: 12px 10px;
}
.thumbs a {
  box-sizing: border-box;
  display: block;
  width: 176px;
  border: 1px solid #888;
  padding: 3px;
  color: inherit;
  text-decoration: none;
}
.column.vle .thumbs a { background: #d8f3d8; }
.column.sra .thumbs a { background: #ffe4c4; }
.thumbs img {
  width: 168px;
  height: 162px;
  object-fit: contain;
  display: block;
  background: #fff;
}
.thumbs .name {
  display: block;
  margin-top: 2px;
  font-size: 11px;
  line-height: 1.2;
  text-align: center;
  color: #222;
  overflow-wrap: anywhere;
}
body.svg .head { margin: 8px 16px 4px; }
body.svg .head h1 {
  font-size: 1rem;
  overflow-wrap: anywhere;
}
body.svg p.crumb { margin: 0 16px 4px; }
body.svg .figures {
  display: flex;
  gap: 16px;
  margin: 0 16px 16px;
}
body.svg .figures img {
  width: 540px;
  height: 520px;
  object-fit: contain;
  background: #fff;
}
body.svg .fasta {
  margin: 0 16px 24px;
  width: 1096px;
}
body.svg .fasta button {
  font: inherit;
  font-size: 0.85rem;
  padding: 2px 10px;
}
body.svg .fasta textarea {
  display: block;
  width: 100%;
  box-sizing: border-box;
  margin-top: 8px;
  font-family: ui-monospace, Consolas, monospace;
  font-size: 13px;
  line-height: 1.35;
  white-space: pre;
  resize: none;
  color: #111;
  background: #fff;
}
""".strip()

NAV_SCRIPT = """
(function () {
  function go(id) {
    var el = document.getElementById(id);
    if (el && el.tagName === "A" && el.getAttribute("href")) {
      location.href = el.href;
    }
  }
  document.addEventListener("keydown", function (event) {
    if (event.defaultPrevented) return;
    if (event.altKey || event.ctrlKey || event.metaKey) return;
    var target = event.target;
    var tag = (target && target.tagName) || "";
    if (tag === "INPUT" || tag === "TEXTAREA" || (target && target.isContentEditable)) {
      return;
    }
    if (event.key === "ArrowLeft") {
      event.preventDefault();
      go("prev");
    } else if (event.key === "ArrowRight") {
      event.preventDefault();
      go("next");
    } else if (event.key === "ArrowDown") {
      event.preventDefault();
      go("down");
    } else if (event.key === "Home") {
      event.preventDefault();
      go("home");
    }
  });
})();
""".strip()


class Hit:
    def __init__(self, label, length, plus, minus):
        self.label = label
        self.length = length
        self.plus = plus
        self.minus = minus
        self.kind = "vle" if label.startswith("VLE_") else "sra"
        self.stem = ""


def _die(message):
    sys.stderr.write(message + "\n")
    sys.exit(1)


def _is_windows_device_name(stem):
    folded = stem.upper()
    if folded in ("CON", "PRN", "AUX", "NUL"):
        return True
    if len(folded) == 4 and folded[:3] in ("COM", "LPT") and folded[3] in "123456789":
        return True
    return False


def _stem_from_label(label, line_no):
    """Match rce_naview stem_from_label: keep [A-Za-z0-9._], cut at 80."""
    chars = []
    for char in label:
        keep = (
            ("A" <= char <= "Z")
            or ("a" <= char <= "z")
            or ("0" <= char <= "9")
            or char in "._"
        )
        chars.append(char if keep else "_")
    stem = "".join(chars)
    if len(stem) > 80:
        stem = stem[:80]
    if stem in ("", ".", "..") or _is_windows_device_name(stem):
        stem = "record_%d" % line_no
    return stem


def _parse_int(text, path, line_number, what):
    try:
        return int(text)
    except ValueError:
        _die("ERROR: %s:%d %s is not an integer" % (path, line_number, what))


def _interval(start_text, end_text, length, path, line_number, strand):
    start = _parse_int(start_text, path, line_number, strand + " start")
    end = _parse_int(end_text, path, line_number, strand + " end")
    if start < 1 or end < start or end > length:
        _die(
            "ERROR: %s:%d %s interval %d-%d is outside 1-%d"
            % (path, line_number, strand, start, end, length)
        )
    if end - start < 1:
        _die("ERROR: %s:%d %s interval is shorter than 2 bases" % (path, line_number, strand))
    return start, end


def load_hits():
    if not _PAIRS.is_file():
        _die("ERROR: missing %s" % _PAIRS)
    hits = []
    seen = set()
    with _PAIRS.open("r", encoding="utf-8", newline="") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        if header != _HEADER:
            _die("ERROR: unexpected header in %s" % _PAIRS)
        for line_number, raw in enumerate(handle, start=2):
            line = raw.rstrip("\r\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) != 10:
                _die("ERROR: %s:%d expected 10 fields" % (_PAIRS, line_number))
            label = fields[0]
            if label in seen:
                _die("ERROR: duplicate label %s" % label)
            seen.add(label)
            length = _parse_int(fields[1], _PAIRS, line_number, "length")
            plus = (
                fields[2],
                _interval(fields[3], fields[4], length, _PAIRS, line_number, "+"),
                fields[5],
            )
            minus = (
                fields[6],
                _interval(fields[7], fields[8], length, _PAIRS, line_number, "-"),
                fields[9],
            )
            if not plus[0] or not minus[0] or not plus[2] or not minus[2]:
                _die("ERROR: %s:%d missing target name or E-value" % (_PAIRS, line_number))
            hits.append(Hit(label, length, plus, minus))
    if not hits:
        _die("ERROR: no rows in %s" % _PAIRS)
    stems = {}
    for index, hit in enumerate(hits, start=1):
        hit.stem = _stem_from_label(hit.label, index)
        previous = stems.get(hit.stem)
        if previous is not None:
            _die("ERROR: %s and %s both write %s.svg" % (previous, hit.label, hit.stem))
        stems[hit.stem] = hit.label
    return hits


def _wanted_sequences(hits):
    vle = {}
    sra_len = {}
    for hit in hits:
        if hit.kind == "vle":
            vle[hit.label] = hit.length
        else:
            sra_len[hit.label] = hit.length
    return vle, sra_len


def _load_vle(wanted):
    if not _VLE_SS.is_file():
        _die("ERROR: missing %s" % _VLE_SS)
    found = {}
    with _VLE_SS.open("r", encoding="utf-8", newline="") as handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.rstrip("\r\n")
            if not line:
                continue
            label = line.split("\t", 1)[0]
            if label not in wanted:
                continue
            fields = line.split("\t")
            if len(fields) != 3:
                _die("ERROR: %s:%d expected label, sequence, dotbracket" % (_VLE_SS, line_number))
            seq = fields[1]
            db = fields[2]
            if len(seq) != wanted[label] or len(db) != wanted[label]:
                _die("ERROR: %s length disagrees with paired table" % label)
            if any(char not in ".()" for char in db):
                _die("ERROR: %s dotbracket is not ()." % label)
            found[label] = (seq, db)
    missing = [label for label in wanted if label not in found]
    if missing:
        _die("ERROR: %d VLE labels missing from %s" % (len(missing), _VLE_SS))
    return found


def _load_sra_db(wanted):
    if not _SRA_SS.is_file():
        _die("ERROR: missing %s" % _SRA_SS)
    found = {}
    with _SRA_SS.open("r", encoding="utf-8", newline="") as handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.rstrip("\r\n")
            if not line:
                continue
            label = line.split("\t", 1)[0]
            if label not in wanted:
                continue
            fields = line.split("\t")
            if len(fields) != 4:
                _die("ERROR: %s:%d expected label, length, MFE, dotbracket" % (_SRA_SS, line_number))
            length = _parse_int(fields[1], _SRA_SS, line_number, "length")
            db = fields[3]
            if length != wanted[label] or len(db) != wanted[label]:
                _die("ERROR: %s length disagrees with paired table" % label)
            if any(char not in ".()" for char in db):
                _die("ERROR: %s dotbracket is not ()." % label)
            found[label] = db
    missing = [label for label in wanted if label not in found]
    if missing:
        _die("ERROR: %d SRA labels missing from %s" % (len(missing), _SRA_SS))
    return found


def _load_fasta(wanted):
    if not _FASTA.is_file():
        _die("ERROR: missing %s" % _FASTA)
    found = {}
    label = None
    chunks = []

    def store():
        if label in wanted:
            seq = "".join(chunks).replace("T", "U").replace("t", "u")
            if len(seq) != wanted[label]:
                _die("ERROR: FASTA length disagrees with paired table for %s" % label)
            found[label] = seq

    with _FASTA.open("r", encoding="utf-8", newline="") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line[0] == ">":
                if label is not None:
                    store()
                label = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.replace(" ", ""))
    if label is not None:
        store()
    missing = [name for name in wanted if name not in found]
    if missing:
        _die("ERROR: %d SRA sequences missing from %s" % (len(missing), _FASTA))
    return found


def prepare():
    hits = load_hits()
    vle_len, sra_len = _wanted_sequences(hits)
    vle = _load_vle(vle_len)
    sra_db = _load_sra_db(sra_len)
    sra_seq = _load_fasta(sra_len)
    _SITE.mkdir(parents=True, exist_ok=True)
    with _DRAW.open("w", encoding="utf-8", newline="\n") as handle:
        for hit in hits:
            if hit.kind == "vle":
                seq, db = vle[hit.label]
            else:
                seq = sra_seq[hit.label]
                db = sra_db[hit.label]
            handle.write("%s\t%s\t%s\n" % (hit.label, seq, db))
    n_vle = sum(1 for hit in hits if hit.kind == "vle")
    n_sra = len(hits) - n_vle
    sys.stdout.write("wrote %d draw rows (%d VLE, %d SRA) to %s\n" % (len(hits), n_vle, n_sra, _DRAW))


def _xy(index, length, radius):
    theta = _TWOPI * float(index) / float(length)
    return (
        _CX + radius * math.cos(theta),
        _CY + radius * math.sin(theta),
    )


def _handles(xi, yi, xj, yj):
    mx = (xi + xj) / 2.0
    my = (yi + yj) / 2.0
    dist = math.hypot(xi - xj, yi - yj)
    bend = _BEND * 0.002
    dx = (_CX - mx) * bend * dist
    dy = (_CY - my) * bend * dist
    left_x = xi + dx
    left_y = yi + dy
    right_x = xj + dx
    right_y = yj + dy
    mid_x = (left_x + right_x) / 2.0
    mid_y = (left_y + right_y) / 2.0
    weight = _HANDLE_B + 1.0
    return (
        (_HANDLE_B * left_x + mid_x) / weight,
        (_HANDLE_B * left_y + mid_y) / weight,
        (_HANDLE_B * right_x + mid_x) / weight,
        (_HANDLE_B * right_y + mid_y) / weight,
    )


def _pairs(db, label):
    stack = []
    pairs = []
    for index, char in enumerate(db):
        if char == "(":
            stack.append(index)
        elif char == ")":
            if not stack:
                _die("ERROR: unbalanced dotbracket for %s" % label)
            opening = stack.pop()
            pairs.append((opening, index))
        elif char != ".":
            _die("ERROR: %s dotbracket is not ()." % label)
    if stack:
        _die("ERROR: unbalanced dotbracket for %s" % label)
    return pairs


def _arrow_bases(start, end, length, r_in, r_out):
    span = float(end - start)
    mid_r = _RADIUS * (r_in + r_out) / 2.0
    arrow = 14.0 * float(length) / (_TWOPI * mid_r)
    if arrow > span / 3.0:
        arrow = span / 3.0
    if arrow < 0.0:
        arrow = 0.0
    return arrow


def _band_path(start, end, length, downstream, r_in, r_out):
    lo = float(start - 1)
    hi = float(end - 1)
    arrow = _arrow_bases(start, end, length, r_in, r_out)
    mid = (r_in + r_out) / 2.0
    commands = []

    def add(index, scale, verb):
        x, y = _xy(index, length, _RADIUS * scale)
        commands.append("%s %.2f %.2f" % (verb, x, y))

    def arc(begin, finish, scale, step):
        pos = begin
        if step > 0:
            while pos <= finish:
                add(pos, scale, "L")
                pos += step
        else:
            while pos >= finish:
                add(pos, scale, "L")
                pos += step
        add(finish, scale, "L")

    if downstream == "hi":
        neck = hi - arrow
        add(lo, r_out, "M")
        arc(lo, neck, r_out, 10.0)
        add(hi, mid, "L")
        add(neck, r_in, "L")
        arc(neck, lo, r_in, -10.0)
    else:
        neck = lo + arrow
        add(lo, mid, "M")
        add(neck, r_out, "L")
        arc(neck, hi, r_out, 10.0)
        add(hi, r_in, "L")
        arc(hi, neck, r_in, -10.0)
    commands.append("Z")
    return " ".join(commands)


def _xml(text):
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _label_size(name, evalue):
    width = 0.64 * _FONT * max(len(name), len(evalue)) + 10.0
    height = _FONT * 2.55
    return width, height


def _rects_hit(one, two):
    return not (
        one[0] + one[2] < two[0]
        or two[0] + two[2] < one[0]
        or one[1] + one[3] < two[1]
        or two[1] + two[3] < one[1]
    )


def _rect_inside(rect):
    x, y, width, height = rect
    return (
        x >= 3.0
        and y >= 3.0
        and x + width <= _FIG_W - 3.0
        and y + height <= _FIG_H - 3.0
    )


def _hits_disk(rect, radius):
    x, y, width, height = rect
    nearest_x = min(max(_CX, x), x + width)
    nearest_y = min(max(_CY, y), y + height)
    return (nearest_x - _CX) ** 2 + (nearest_y - _CY) ** 2 < radius * radius


def _place_labels(labels, length):
    band = _RADIUS * _MINUS_OUT + 4.0
    placed = []
    for name, evalue, index in labels:
        theta = _TWOPI * float(index) / float(length)
        ox = math.cos(theta)
        oy = math.sin(theta)
        tx = -oy
        ty = ox
        width, height = _label_size(name, evalue)
        best = None
        best_score = None
        for step in range(12):
            scale = _LABEL_R + 0.08 * step
            for shift_i in range(-24, 25):
                shift = shift_i * 8.0
                center_x = _CX + _RADIUS * scale * ox + shift * tx
                center_y = _CY + _RADIUS * scale * oy + shift * ty
                rect = (center_x - width / 2.0, center_y - height / 2.0, width, height)
                if not _rect_inside(rect) or _hits_disk(rect, band):
                    continue
                if any(_rects_hit(rect, other) for _name, _evalue, other in placed):
                    continue
                score = abs(scale - _LABEL_R) * 80.0 + abs(shift)
                if best_score is None or score < best_score:
                    best_score = score
                    best = rect
        if best is None:
            _die("ERROR: no room for ribozyme label %s %s" % (name, evalue))
        placed.append((name, evalue, best))
    return placed


def _jupiter_svg(db, hit):
    length = len(db)
    parts = [
        '<circle cx="%.2f" cy="%.2f" r="%.2f" stroke="#000000" stroke-width="2" fill="#ffffff"/>'
        % (_CX, _CY, _RADIUS)
    ]
    for opening, closing in _pairs(db, hit.label):
        xi, yi = _xy(opening, length, _RADIUS)
        xj, yj = _xy(closing, length, _RADIUS)
        hx1, hy1, hx2, hy2 = _handles(xi, yi, xj, yj)
        parts.append(
            '<path d="M%.2f %.2f C%.2f %.2f %.2f %.2f %.2f %.2f" fill="none" '
            'stroke="lightskyblue" stroke-width="1.5"/>'
            % (xi, yi, hx1, hy1, hx2, hy2, xj, yj)
        )
    labels = []
    for downstream, color, r_in, r_out, strand in (
        ("hi", "tomato", _PLUS_IN, _PLUS_OUT, hit.plus),
        ("lo", "limegreen", _MINUS_IN, _MINUS_OUT, hit.minus),
    ):
        name, interval, evalue = strand
        start, end = interval
        parts.append(
            '<path d="%s" fill="%s" stroke="none"/>'
            % (_band_path(start, end, length, downstream, r_in, r_out), color)
        )
        midpoint = ((start - 1) + (end - 1)) / 2.0
        labels.append((name, evalue, midpoint))
    for name, evalue, rect in _place_labels(labels, length):
        x, y, width, height = rect
        center_x = x + width / 2.0
        center_y = y + height / 2.0
        parts.append(
            '<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#ffffff" stroke="none"/>'
            % (x, y, width, height)
        )
        parts.append(
            '<text x="%.2f" y="%.2f" text-anchor="middle" dominant-baseline="central" '
            'font-family="sans-serif" font-size="%.1f" fill="#000000">%s</text>'
            % (center_x, center_y - 0.62 * _FONT, _FONT, _xml(name))
        )
        parts.append(
            '<text x="%.2f" y="%.2f" text-anchor="middle" dominant-baseline="central" '
            'font-family="sans-serif" font-size="%.1f" fill="#000000">%s</text>'
            % (center_x, center_y + 0.62 * _FONT, _FONT, _xml(evalue))
        )
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<svg xmlns="http://www.w3.org/2000/svg" width="%.0f" height="%.0f" '
        'viewBox="0 0 %.0f %.0f">\n'
        '<rect width="100%%" height="100%%" fill="#ffffff"/>\n'
        "%s\n</svg>\n"
    ) % (_FIG_W, _FIG_H, _FIG_W, _FIG_H, "\n".join(parts))


def _load_draw():
    if not _DRAW.is_file():
        _die("ERROR: missing %s" % _DRAW)
    brackets = {}
    sequences = {}
    with _DRAW.open("r", encoding="utf-8", newline="") as handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.rstrip("\r\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) != 3:
                _die("ERROR: %s:%d expected label, sequence, dotbracket" % (_DRAW, line_number))
            label, seq, db = fields
            if label in brackets:
                _die("ERROR: duplicate label %s in %s" % (label, _DRAW))
            brackets[label] = db
            sequences[label] = seq
    return brackets, sequences


_TEXT_RE = re.compile(r'<text x="([-0-9.]+)" y="([-0-9.]+)"')
_STROKE_RE = re.compile(r'stroke="#212121" stroke-width="([0-9.]+)"')
_RBZ_RE = re.compile(r'\s*<g id="rbz">.*?</g>', re.DOTALL)


def _color_naview(path, hit):
    if not path.is_file():
        _die("ERROR: missing %s" % path)
    text = path.read_text(encoding="utf-8")
    text = _RBZ_RE.sub("", text)
    coords = [(float(x), float(y)) for x, y in _TEXT_RE.findall(text)]
    if len(coords) != hit.length:
        _die("ERROR: %s has %d bases, expected %d" % (path, len(coords), hit.length))
    stroke = _STROKE_RE.search(text)
    if stroke is None:
        _die("ERROR: %s has no backbone stroke" % path)
    width = 9.0 * float(stroke.group(1))
    parts = ['<g id="rbz">']
    for color, strand in (("tomato", hit.plus), ("limegreen", hit.minus)):
        start, end = strand[1]
        points = coords[start - 1 : end]
        if len(points) < 2:
            _die("ERROR: %s %s ribozyme is shorter than two bases" % (hit.label, color))
        drawn = " ".join("%.2f,%.2f" % point for point in points)
        parts.append(
            '<polyline points="%s" fill="none" stroke="%s" stroke-width="%.2f" '
            'stroke-linecap="round" stroke-linejoin="round"/>' % (drawn, color, width)
        )
    parts.append("</g>")
    close = text.rfind("</g>")
    if close < 0:
        _die("ERROR: %s has no naview group" % path)
    text = text[:close] + "\n" + "\n".join(parts) + "\n" + text[close:]
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


def write_jupiter():
    hits = load_hits()
    brackets, _sequences = _load_draw()
    _JUP_DIR.mkdir(parents=True, exist_ok=True)
    for hit in hits:
        db = brackets.get(hit.label)
        if db is None:
            _die("ERROR: no dotbracket for %s" % hit.label)
        if len(db) != hit.length:
            _die("ERROR: %s dotbracket length disagrees with paired table" % hit.label)
        path = _JUP_DIR / ("%s.svg" % hit.stem)
        with path.open("w", encoding="utf-8", newline="\n") as handle:
            handle.write(_jupiter_svg(db, hit))
        _color_naview(_SVG_DIR / ("%s.svg" % hit.stem), hit)
    sys.stdout.write("wrote %d jupiter plots to %s\n" % (len(hits), _JUP_DIR))


def _document(title, body, body_class=None):
    body_attr = ' class="%s"' % body_class if body_class else ""
    return (
        "<!DOCTYPE html>\n"
        "<html>\n"
        "<head>\n"
        '<meta charset="utf-8">\n'
        "<title>%s</title>\n"
        "<style>\n%s\n</style>\n"
        "</head>\n"
        "<body%s>\n"
        "%s\n"
        "</body>\n"
        "</html>\n"
    ) % (html.escape(title), STYLE, body_attr, body)


def _write_html(name, text):
    path = _SITE / name
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


def _clear_html():
    if not _SITE.is_dir():
        return
    for path in _SITE.glob("*.html"):
        path.unlink()


def _src(path):
    stamp = int(path.stat().st_mtime)
    relative = Path(os.path.relpath(path, _SITE)).as_posix()
    return "%s?v=%d" % (relative, stamp)


def _nav_button(element_id, href, label, shortcut_name):
    tip = html.escape(shortcut_name, quote=True)
    text = html.escape(label)
    if not href:
        return '<span title="%s" aria-disabled="true">%s</span>' % (tip, text)
    return '<a id="%s" href="%s" title="%s">%s</a>' % (
        html.escape(element_id, quote=True),
        html.escape(href, quote=True),
        tip,
        text,
    )


def _shortcut(element_id, href):
    if not href:
        return ""
    return '<a id="%s" href="%s" hidden></a>' % (
        html.escape(element_id, quote=True),
        html.escape(href, quote=True),
    )


def _neighbors(names, index):
    prev_href = names[index - 1] if index else None
    next_href = names[index + 1] if index + 1 < len(names) else None
    return prev_href, next_href


def _page_nav(prev_href, next_href, home_href="index.html", down_href=None):
    buttons = [
        _nav_button("prev", prev_href, "Prev", "Left arrow"),
        _nav_button("next", next_href, "Next", "Right arrow"),
        _nav_button("home", home_href, "Home", "Home"),
    ]
    parts = ['<nav class="jump">%s</nav>' % "".join(buttons)]
    down = _shortcut("down", down_href)
    if down:
        parts.append(down)
    parts.append("<script>\n%s\n</script>" % NAV_SCRIPT)
    return "\n".join(parts)


def _page_name(stem):
    return "%s.html" % stem


COPY_SCRIPT = """
document.getElementById("copy-fasta").addEventListener("click", function () {
  var box = document.getElementById("fasta");
  var text = box.value;
  box.focus();
  box.select();
  var copied = false;
  try {
    copied = document.execCommand("copy");
  } catch (err) {
    copied = false;
  }
  if (!copied && navigator.clipboard && navigator.clipboard.writeText) {
    navigator.clipboard.writeText(text);
  }
});
""".strip()


def _fasta(label, sequence):
    lines = [">%s" % label]
    for start in range(0, len(sequence), 60):
        lines.append(sequence[start : start + 60])
    return "\n".join(lines) + "\n"


def _fasta_block(label, sequence):
    text = _fasta(label, sequence)
    rows = text.count("\n")
    return "\n".join(
        [
            '<div class="fasta">',
            '<button type="button" id="copy-fasta">Copy</button>',
            '<textarea id="fasta" readonly rows="%d">%s</textarea>' % (rows, html.escape(text)),
            "<script>\n%s\n</script>" % COPY_SCRIPT,
            "</div>",
        ]
    )


def _card(hit):
    src = _src(_JUP_DIR / ("%s.svg" % hit.stem))
    return (
        '<a href="%s"><img src="%s" alt="%s"><span class="name">%s</span></a>'
        % (
            html.escape(_page_name(hit.stem), quote=True),
            html.escape(src, quote=True),
            html.escape(hit.label, quote=True),
            html.escape(hit.label),
        )
    )


def _column(kind, title, hits):
    return '<section class="column %s"><h2>%s</h2><div class="thumbs">%s</div></section>' % (
        kind,
        html.escape(title),
        "".join(_card(hit) for hit in hits),
    )


def write_html():
    hits = load_hits()
    vles = [hit for hit in hits if hit.kind == "vle"]
    sras = [hit for hit in hits if hit.kind == "sra"]
    ordered = vles + sras
    for hit in ordered:
        svg = _SVG_DIR / ("%s.svg" % hit.stem)
        jupiter = _JUP_DIR / ("%s.svg" % hit.stem)
        if not svg.is_file():
            _die("ERROR: missing %s" % svg)
        if not jupiter.is_file():
            _die("ERROR: missing %s" % jupiter)
    _SITE.mkdir(parents=True, exist_ok=True)
    _clear_html()
    sequences = _load_draw()[1]
    pages = [_page_name(hit.stem) for hit in ordered]
    index_body = "\n".join(
        [
            '<div class="head">',
            _page_nav(None, None, home_href=None, down_href=pages[0]),
            "<h1>Avsun spikonomics</h1>",
            "</div>",
            '<div class="columns">%s%s</div>' % (_column("vle", "Avsun", vles), _column("sra", "SRA", sras)),
        ]
    )
    _write_html("index.html", _document("Avsun spikonomics", index_body))
    for index, hit in enumerate(ordered):
        prev_href, next_href = _neighbors(pages, index)
        naview_src = _src(_SVG_DIR / ("%s.svg" % hit.stem))
        jupiter_src = _src(_JUP_DIR / ("%s.svg" % hit.stem))
        sequence = sequences.get(hit.label)
        if sequence is None:
            _die("ERROR: no sequence for %s" % hit.label)
        if len(sequence) != hit.length:
            _die("ERROR: %s sequence length disagrees with paired table" % hit.label)
        body = "\n".join(
            [
                '<div class="head">',
                _page_nav(prev_href, next_href),
                "<h1>%s</h1>" % html.escape(hit.label),
                "</div>",
                '<p class="crumb"><a href="index.html">Avsun spikonomics</a></p>',
                '<div class="figures">',
                '<img src="%s" alt="%s">'
                % (html.escape(naview_src, quote=True), html.escape("naview " + hit.label, quote=True)),
                '<img src="%s" alt="%s">'
                % (html.escape(jupiter_src, quote=True), html.escape("jupiter " + hit.label, quote=True)),
                "</div>",
                _fasta_block(hit.label, sequence),
            ]
        )
        _write_html(_page_name(hit.stem), _document(hit.label, body, body_class="svg"))
    sys.stdout.write(
        "wrote %d sequence pages (%d VLE, %d SRA) to %s\n" % (len(ordered), len(vles), len(sras), _SITE)
    )


def main():
    parser = argparse.ArgumentParser(description="Build the paired-ribozyme website.")
    parser.add_argument("stage", choices=("prepare", "jupiter", "html"))
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare()
    elif args.stage == "jupiter":
        write_jupiter()
    else:
        write_html()


if __name__ == "__main__":
    main()
