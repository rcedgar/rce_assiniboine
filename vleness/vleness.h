#pragma once

#include <string>

// One circle scored by flatness and pct_bulge. score is the calibrated
// log-odds of carrying a ribozyme, a * (LLR(flatness) + LLR(pct_bulge)) + b,
// with one table and one (a, b) per length bin.
// See doc/claude_rodness_called_flatness.md.
struct VlenessScore {
    int length;
    double flatness;
    double pct_bulge;
    double score;
};

// Score a circular dot-bracket of '(' ')' and '.'.
// On success fills score and returns true.
// On a malformed structure returns false and, when error is not null,
// sets a short reason. Does not throw.
bool vleness_score(const std::string& dot_bracket, VlenessScore* score, std::string* error);
