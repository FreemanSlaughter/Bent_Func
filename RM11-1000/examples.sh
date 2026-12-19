#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
python3 -B explicit.py
python3 -B geometry.py
python3 -B audit_search.py
