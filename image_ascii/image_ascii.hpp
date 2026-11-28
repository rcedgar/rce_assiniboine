#pragma once

#include <string>
#include <vector>

// TSV-safe ASCII for a packed 1-bit bitmap. Bit 1 is white, bit 0 is black,
// MSB is the left pixel, and unused bits in the last byte are 0.
// The text is standard base64: no tab, CR, or LF.
bool image_ascii_encode(const unsigned char* bits, int stride, int width, int height, std::string* text);
bool image_ascii_decode(const char* text, size_t n, std::vector<unsigned char>* bits, int* width, int* height,
                        int* stride);

// Decode the golden strings in thumb_ascii/golden.txt and encode them again.
// The working directory is the repository root.
void image_ascii_self_test();
