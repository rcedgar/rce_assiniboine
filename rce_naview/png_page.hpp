#pragma once

#include "naview.hpp"

#include <vector>

// Write a 1-bit grayscale PNG of the structure, black strokes on white.
// width and height are pixels, each from 1 to 8192. The drawing uses the
// same min-height rotation as the SVG. Returns false if the file cannot
// be written.
bool write_naview_png(const char* path, const NavLayout* layout, bool circular, int width,
                      int height);

// Packed 1-bit bitmap, white bit 1, MSB left. bits->size() is stride * height.
void render_naview_bits(const NavLayout* layout, bool circular, int width, int height,
                        std::vector<unsigned char>* bits, int* stride);
