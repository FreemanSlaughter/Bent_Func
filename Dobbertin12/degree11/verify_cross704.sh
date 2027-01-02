#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
PYTHONDONTWRITEBYTECODE=1 python3 check_cross704.py | diff -u cross704_checks.txt -
