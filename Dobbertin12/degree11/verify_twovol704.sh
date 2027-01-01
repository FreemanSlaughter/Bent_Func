#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
python3 check_twovol704.py | diff -u twovol704_checks.txt -
