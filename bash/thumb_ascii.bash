#!/bin/bash -e

cd "$(dirname "$0")/.."
mkdir -p thumb_ascii
python3 -u py/thumb_ascii.py
