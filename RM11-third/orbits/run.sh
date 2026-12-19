#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B line_bound.py
python3 -B verify_search.py
