#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
PYTHONDONTWRITEBYTECODE=1 python3 check_smallcross704.py | diff -u smallcross704_checks.txt -
