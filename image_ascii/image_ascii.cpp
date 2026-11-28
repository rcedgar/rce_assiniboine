#include "image_ascii.hpp"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#define asserta(cond)                                                                        \
    do {                                                                                     \
        if (!(cond)) {                                                                       \
            std::fprintf(stderr, "asserta failed: %s:%d: %s\n", __FILE__, __LINE__, #cond); \
            std::abort();                                                                    \
        }                                                                                     \
    } while (0)

static const char kB64[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

static int b64_value(char c) {
    if (c >= 'A' && c <= 'Z') {
        return c - 'A';
    }
    if (c >= 'a' && c <= 'z') {
        return c - 'a' + 26;
    }
    if (c >= '0' && c <= '9') {
        return c - '0' + 52;
    }
    if (c == '+') {
        return 62;
    }
    if (c == '/') {
        return 63;
    }
    return -1;
}

static void b64_encode(const unsigned char* data, size_t n, std::string* out) {
    out->clear();
    out->reserve((n + 2) / 3 * 4);
    size_t i = 0;
    while (i + 3 <= n) {
        unsigned v = (static_cast<unsigned>(data[i]) << 16) | (static_cast<unsigned>(data[i + 1]) << 8) |
                     static_cast<unsigned>(data[i + 2]);
        out->push_back(kB64[(v >> 18) & 63]);
        out->push_back(kB64[(v >> 12) & 63]);
        out->push_back(kB64[(v >> 6) & 63]);
        out->push_back(kB64[v & 63]);
        i += 3;
    }
    if (i < n) {
        unsigned v = static_cast<unsigned>(data[i]) << 16;
        if (i + 1 < n) {
            v |= static_cast<unsigned>(data[i + 1]) << 8;
        }
        out->push_back(kB64[(v >> 18) & 63]);
        out->push_back(kB64[(v >> 12) & 63]);
        if (i + 1 < n) {
            out->push_back(kB64[(v >> 6) & 63]);
        } else {
            out->push_back('=');
        }
        out->push_back('=');
    }
}

static bool b64_decode(const char* text, size_t n, std::vector<unsigned char>* out) {
    out->clear();
    if ((n % 4) != 0) {
        return false;
    }
    for (size_t i = 0; i < n; i += 4) {
        int v0 = b64_value(text[i]);
        int v1 = b64_value(text[i + 1]);
        int v2 = text[i + 2] == '=' ? -2 : b64_value(text[i + 2]);
        int v3 = text[i + 3] == '=' ? -2 : b64_value(text[i + 3]);
        if (v0 < 0 || v1 < 0 || v2 == -1 || v3 == -1) {
            return false;
        }
        if (v2 == -2 && v3 != -2) {
            return false;
        }
        unsigned v = (static_cast<unsigned>(v0) << 18) | (static_cast<unsigned>(v1) << 12);
        out->push_back(static_cast<unsigned char>((v >> 16) & 0xFF));
        if (v2 >= 0) {
            v |= static_cast<unsigned>(v2) << 6;
            out->push_back(static_cast<unsigned char>((v >> 8) & 0xFF));
        }
        if (v3 >= 0) {
            v |= static_cast<unsigned>(v3);
            out->push_back(static_cast<unsigned char>(v & 0xFF));
        }
    }
    return true;
}

static void put_u16(std::vector<unsigned char>* out, int value) {
    out->push_back(static_cast<unsigned char>((value >> 8) & 0xFF));
    out->push_back(static_cast<unsigned char>(value & 0xFF));
}

static void put_varint(std::vector<unsigned char>* out, int n) {
    while (n >= 128) {
        out->push_back(static_cast<unsigned char>((n & 127) | 128));
        n >>= 7;
    }
    out->push_back(static_cast<unsigned char>(n));
}

static bool get_varint(const unsigned char* data, size_t n, size_t* i, int* value) {
    int acc = 0;
    int shift = 0;
    while (true) {
        if (*i >= n || shift > 28) {
            return false;
        }
        unsigned char b = data[*i];
        *i += 1;
        acc |= static_cast<int>(b & 127) << shift;
        if ((b & 128) == 0) {
            *value = acc;
            return true;
        }
        shift += 7;
    }
}

static int bit_white(const unsigned char* row, int x) {
    return (row[x >> 3] >> (7 - (x & 7))) & 1;
}

static bool row_white(const unsigned char* row, int width) {
    int full = width / 8;
    for (int i = 0; i < full; ++i) {
        if (row[i] != 0xFF) {
            return false;
        }
    }
    int rem = width & 7;
    if (rem != 0) {
        unsigned mask = (0xFFu << (8 - rem)) & 0xFFu;
        if ((row[full] & mask) != mask) {
            return false;
        }
    }
    return true;
}

static void fill_white_row(unsigned char* row, int width, int stride) {
    for (int i = 0; i < stride; ++i) {
        row[i] = 0xFF;
    }
    int rem = width & 7;
    if (rem != 0) {
        row[stride - 1] = static_cast<unsigned char>((0xFFu << (8 - rem)) & 0xFFu);
    }
}

static void paint_runs(const std::vector<int>& runs, int width, unsigned char* row, int stride) {
    for (int i = 0; i < stride; ++i) {
        row[i] = 0;
    }
    int x = 0;
    bool white = true;
    for (size_t r = 0; r < runs.size(); ++r) {
        int n = runs[r];
        for (int k = 0; k < n; ++k) {
            if (white && x < width) {
                row[x >> 3] = static_cast<unsigned char>(row[x >> 3] | (1u << (7 - (x & 7))));
            }
            x += 1;
        }
        white = !white;
    }
    (void)width;
}

bool image_ascii_encode(const unsigned char* bits, int stride, int width, int height, std::string* text) {
    if (!bits || !text || width < 1 || height < 1 || width > 8192 || height > 8192 || stride < (width + 7) / 8) {
        return false;
    }
    std::vector<unsigned char> payload;
    payload.reserve(static_cast<size_t>(stride) * static_cast<size_t>(height));
    payload.push_back(2);
    put_u16(&payload, width);
    put_u16(&payload, height);
    int y = 0;
    while (y < height) {
        const unsigned char* row = bits + static_cast<size_t>(y) * static_cast<size_t>(stride);
        if (row_white(row, width)) {
            int n = 1;
            while (y + n < height && n < 127 &&
                   row_white(bits + static_cast<size_t>(y + n) * static_cast<size_t>(stride), width)) {
                n += 1;
            }
            payload.push_back(static_cast<unsigned char>(n));
            y += n;
            continue;
        }
        payload.push_back(0);
        int color = 1;
        int run = 0;
        for (int x = 0; x < width; ++x) {
            int bit = bit_white(row, x);
            if (bit == color) {
                run += 1;
            } else {
                put_varint(&payload, run);
                color = bit;
                run = 1;
            }
        }
        put_varint(&payload, run);
        y += 1;
    }
    b64_encode(payload.data(), payload.size(), text);
    return true;
}

bool image_ascii_decode(const char* text, size_t n, std::vector<unsigned char>* bits, int* width, int* height,
                        int* stride_out) {
    if (!text || !bits || !width || !height || !stride_out) {
        return false;
    }
    std::vector<unsigned char> payload;
    if (!b64_decode(text, n, &payload) || payload.size() < 5 || payload[0] != 2) {
        return false;
    }
    int w = (static_cast<int>(payload[1]) << 8) | static_cast<int>(payload[2]);
    int h = (static_cast<int>(payload[3]) << 8) | static_cast<int>(payload[4]);
    if (w < 1 || h < 1 || w > 8192 || h > 8192) {
        return false;
    }
    int stride = (w + 7) / 8;
    bits->assign(static_cast<size_t>(stride) * static_cast<size_t>(h), 0);
    size_t i = 5;
    int y = 0;
    while (y < h) {
        if (i >= payload.size()) {
            return false;
        }
        unsigned char tag = payload[i];
        i += 1;
        if (tag != 0) {
            if (y + static_cast<int>(tag) > h) {
                return false;
            }
            for (int k = 0; k < static_cast<int>(tag); ++k) {
                fill_white_row(bits->data() + static_cast<size_t>(y) * static_cast<size_t>(stride), w, stride);
                y += 1;
            }
            continue;
        }
        std::vector<int> runs;
        int got = 0;
        while (got < w) {
            int run = 0;
            if (!get_varint(payload.data(), payload.size(), &i, &run) || run < 0) {
                return false;
            }
            got += run;
            runs.push_back(run);
            if (runs.size() > static_cast<size_t>(w + 1)) {
                return false;
            }
        }
        if (got != w) {
            return false;
        }
        paint_runs(runs, w, bits->data() + static_cast<size_t>(y) * static_cast<size_t>(stride), stride);
        y += 1;
    }
    if (y != h || i != payload.size()) {
        return false;
    }
    *width = w;
    *height = h;
    *stride_out = stride;
    return true;
}

void image_ascii_self_test() {
    FILE* f = std::fopen("thumb_ascii/golden.txt", "rb");
    asserta(f);
    int checked = 0;
    std::string line;
    int c = std::fgetc(f);
    while (c != EOF) {
        line.clear();
        while (c != EOF && c != '\n') {
            line.push_back(static_cast<char>(c));
            c = std::fgetc(f);
        }
        if (c == '\n') {
            c = std::fgetc(f);
        }
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        size_t tab = line.find('\t');
        asserta(tab != std::string::npos);
        const char* text = line.c_str() + tab + 1;
        size_t n = line.size() - tab - 1;
        std::vector<unsigned char> bits;
        int w = 0;
        int h = 0;
        int stride = 0;
        asserta(image_ascii_decode(text, n, &bits, &w, &h, &stride));
        std::string again;
        asserta(image_ascii_encode(bits.data(), stride, w, h, &again));
        asserta(again.size() == n);
        asserta(std::memcmp(again.data(), text, n) == 0);
        checked += 1;
    }
    std::fclose(f);
    asserta(checked >= 1);
}
