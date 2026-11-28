#!/usr/bin/env python3
"""Search exact TSV-safe encodings of the 1-bit thumbnails.

The field is standard base64 of a payload. Base64 uses no tab, CR, or LF.
Each payload starts with a method byte, then big-endian width and height.
"""

import base64
import glob
import os
import struct
import sys
import zlib

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
AVSUN = os.path.join(ROOT, "big_avsum_thumbs", "avsun_thumbnails")
DECOY = os.path.join(ROOT, "big_avsum_thumbs", "decoy_thumbnails")
REPORT = os.path.join(ROOT, "thumb_ascii", "report.txt")
GOLDEN = os.path.join(ROOT, "thumb_ascii", "golden.txt")


def decode_png(data):
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("not a png")
    pos = 8
    idat = b""
    width = height = None
    while pos + 12 <= len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        kind = data[pos + 4 : pos + 8]
        chunk = data[pos + 8 : pos + 8 + length]
        if kind == b"IHDR":
            width, height = struct.unpack(">II", chunk[:8])
            if chunk[8] != 1 or chunk[9] != 0:
                raise ValueError("not 1-bit gray")
        elif kind == b"IDAT":
            idat += chunk
        elif kind == b"IEND":
            break
        pos += 12 + length
    raw = zlib.decompress(idat)
    stride = (width + 7) // 8
    rows = []
    for y in range(height):
        off = y * (stride + 1)
        if raw[off] != 0:
            raise ValueError("filtered row")
        rows.append(raw[off + 1 : off + 1 + stride])
    return width, height, rows


def bit_white(rows, x):
    return (rows[x >> 3] >> (7 - (x & 7))) & 1


def row_is_white(row, width):
    stride = (width + 7) // 8
    full = width // 8
    for i in range(full):
        if row[i] != 0xFF:
            return False
    rem = width & 7
    if rem:
        mask = (0xFF << (8 - rem)) & 0xFF
        if (row[full] & mask) != mask:
            return False
    return True


def put_varint(out, n):
    while n >= 128:
        out.append((n & 127) | 128)
        n >>= 7
    out.append(n)


def get_varint(data, i):
    n = 0
    shift = 0
    while True:
        if i >= len(data):
            raise ValueError("truncated varint")
        b = data[i]
        i += 1
        n |= (b & 127) << shift
        if (b & 128) == 0:
            return n, i
        shift += 7
        if shift > 28:
            raise ValueError("varint too long")


def b64(payload):
    return base64.b64encode(bytes(payload)).decode("ascii")


def header(method, width, height):
    return bytearray([method]) + bytearray(struct.pack(">HH", width, height))


def runs_of_row(row, width):
    """Run lengths starting on white. PNG bit 1 is white."""
    runs = []
    color = 1
    n = 0
    for x in range(width):
        bit = bit_white(row, x)
        if bit == color:
            n += 1
        else:
            runs.append(n)
            color = bit
            n = 1
    runs.append(n)
    if sum(runs) != width:
        raise ValueError("run sum")
    return runs


def paint_runs(runs, width):
    row = bytearray((width + 7) // 8)
    x = 0
    white = True
    for n in runs:
        for _ in range(n):
            if white:
                row[x >> 3] |= 1 << (7 - (x & 7))
            x += 1
        white = not white
    if x != width:
        raise ValueError("paint width")
    return bytes(row)


def encode_packed(width, height, rows):
    payload = header(1, width, height)
    for row in rows:
        payload.extend(row)
    return payload


def decode_packed(payload):
    if payload[0] != 1 or len(payload) < 5:
        raise ValueError("packed")
    width, height = struct.unpack(">HH", payload[1:5])
    stride = (width + 7) // 8
    body = payload[5:]
    if len(body) != stride * height:
        raise ValueError("packed size")
    rows = [body[y * stride : (y + 1) * stride] for y in range(height)]
    return width, height, rows


def encode_row_rle(width, height, rows):
    payload = header(2, width, height)
    y = 0
    while y < height:
        if row_is_white(rows[y], width):
            n = 1
            while y + n < height and n < 127 and row_is_white(rows[y + n], width):
                n += 1
            payload.append(n)
            y += n
            continue
        payload.append(0)
        for n in runs_of_row(rows[y], width):
            put_varint(payload, n)
        y += 1
    return payload


def decode_row_rle(payload):
    if payload[0] != 2 or len(payload) < 5:
        raise ValueError("rle")
    width, height = struct.unpack(">HH", payload[1:5])
    stride = (width + 7) // 8
    white = bytes([0xFF]) * stride
    # padding bits in the last byte must be white (1) only in the used bits;
    # clear_padding sets unused bits to 0 in the PNG. Match that.
    if width & 7:
        mask = (0xFF << (8 - (width & 7))) & 0xFF
        white = bytearray(white)
        white[-1] = mask
        white = bytes(white)
    rows = []
    i = 5
    while len(rows) < height:
        if i >= len(payload):
            raise ValueError("truncated rle")
        tag = payload[i]
        i += 1
        if tag != 0:
            for _ in range(tag):
                rows.append(white)
            continue
        runs = []
        got = 0
        while got < width:
            n, i = get_varint(payload, i)
            runs.append(n)
            got += n
        if got != width:
            raise ValueError("rle width")
        rows.append(paint_runs(runs, width))
    if len(rows) != height or i != len(payload):
        raise ValueError("rle tail")
    return width, height, [bytes(r) for r in rows]


def black_runs(rows, width, height):
    runs = []
    for y in range(height):
        x = 0
        while x < width:
            if bit_white(rows[y], x) == 0:
                start = x
                x += 1
                while x < width and bit_white(rows[y], x) == 0:
                    x += 1
                runs.append((y, start, x - start))
            else:
                x += 1
    return runs


def encode_black(width, height, rows):
    payload = header(3, width, height)
    runs = black_runs(rows, width, height)
    put_varint(payload, len(runs))
    prev_row = 0
    prev_start = 0
    for y, start, length in runs:
        put_varint(payload, y - prev_row)
        if y == prev_row:
            put_varint(payload, start - prev_start)
        else:
            put_varint(payload, start)
        put_varint(payload, length)
        prev_row = y
        prev_start = start
    return payload


def decode_black(payload):
    if payload[0] != 3 or len(payload) < 5:
        raise ValueError("black")
    width, height = struct.unpack(">HH", payload[1:5])
    stride = (width + 7) // 8
    rows = [bytearray(stride) for _ in range(height)]
    for row in rows:
        for i in range(stride):
            row[i] = 0xFF
        if width & 7:
            row[-1] = (0xFF << (8 - (width & 7))) & 0xFF
    i = 5
    n, i = get_varint(payload, i)
    prev_row = 0
    prev_start = 0
    for k in range(n):
        dy, i = get_varint(payload, i)
        y = prev_row + dy
        ds, i = get_varint(payload, i)
        start = ds if dy != 0 else prev_start + ds
        length, i = get_varint(payload, i)
        for x in range(start, start + length):
            rows[y][x >> 3] &= ~(1 << (7 - (x & 7)))
        prev_row = y
        prev_start = start
    if i != len(payload):
        raise ValueError("black tail")
    return width, height, [bytes(r) for r in rows]


def xor_rows(rows, width):
    stride = (width + 7) // 8
    out = [rows[0]]
    for y in range(1, len(rows)):
        mixed = bytearray(stride)
        for i in range(stride):
            mixed[i] = rows[y][i] ^ rows[y - 1][i]
        out.append(bytes(mixed))
    return out


def unxor_rows(rows):
    out = [bytearray(rows[0])]
    for y in range(1, len(rows)):
        mixed = bytearray(len(rows[y]))
        for i in range(len(rows[y])):
            mixed[i] = rows[y][i] ^ out[y - 1][i]
        out.append(mixed)
    return [bytes(r) for r in out]


def encode_xor_rle(width, height, rows):
    mixed = xor_rows(rows, width)
    payload = encode_row_rle(width, height, mixed)
    payload[0] = 4
    return payload


def decode_xor_rle(payload):
    body = bytearray(payload)
    body[0] = 2
    width, height, mixed = decode_row_rle(body)
    return width, height, unxor_rows(mixed)


CODECS = (
    ("packed", encode_packed, decode_packed),
    ("row_rle", encode_row_rle, decode_row_rle),
    ("black_runs", encode_black, decode_black),
    ("xor_rle", encode_xor_rle, decode_xor_rle),
)


def clear_pad(row, width):
    row = bytearray(row)
    rem = width & 7
    if rem:
        mask = (0xFF << (8 - rem)) & 0xFF
        row[-1] &= mask
    return bytes(row)


def load_dirs():
    images = []
    for folder in (AVSUN, DECOY):
        paths = sorted(glob.glob(os.path.join(folder, "*.png")))
        for path in paths:
            width, height, rows = decode_png(open(path, "rb").read())
            rows = [clear_pad(row, width) for row in rows]
            images.append((os.path.basename(path), width, height, rows))
    return images


def field_of(payload):
    text = b64(payload)
    if any(c in text for c in "\t\r\n"):
        raise ValueError("tsv unsafe")
    return text


def main():
    images = load_dirs()
    if not images:
        sys.exit("thumb_ascii.py: no pngs")
    scores = []
    for name, encode, decode in CODECS:
        lengths = []
        for _base, width, height, rows in images:
            payload = encode(width, height, rows)
            got_w, got_h, got_rows = decode(payload)
            if got_w != width or got_h != height or got_rows != rows:
                sys.exit("thumb_ascii.py: round trip failed for " + name)
            lengths.append(len(field_of(payload)))
        lengths.sort()
        scores.append((sum(lengths) / len(lengths), lengths[len(lengths) // 2], lengths[-1], name, lengths))
    scores.sort()
    os.makedirs(os.path.dirname(REPORT), exist_ok=True)
    lines = ["images %d" % len(images), "winner %s" % scores[0][3]]
    for mean, median, longest, name, _lengths in scores:
        lines.append("%s mean %.2f median %d max %d" % (name, mean, median, longest))
    golden = []
    winner_name = scores[0][3]
    encode = dict((n, e) for n, e, _d in CODECS)[winner_name]
    for base, width, height, rows in images[:3]:
        text = field_of(encode(width, height, rows))
        golden.append(base + "\t" + text)
        lines.append("golden %s chars %d" % (base, len(text)))
    text = "\n".join(lines) + "\n"
    with open(REPORT, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    with open(GOLDEN, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(golden) + "\n")
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
