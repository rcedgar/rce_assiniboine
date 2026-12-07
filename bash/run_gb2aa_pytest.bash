#!/bin/bash -e

# Unit tests for py/gb2aa.py (GenBank -> amino acid extraction).
# Run from bash/. gb2aa itself is standard-library only; pytest is needed.
python3 -m pytest -q ../py/test_gb2aa.py
