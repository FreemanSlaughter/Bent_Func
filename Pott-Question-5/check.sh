#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -c 'import sys
if not __debug__ or sys.version_info < (3,10):
    sys.exit("Use Python 3.10 or later with assertions enabled.")'
for test in ten eight peaks
do
    python3 "nonlinearity/${test}_check.py" | diff -u "nonlinearity/${test}-checks.txt" -
done
printf '%s\n' 'Both examples and all five scalar profiles match the transcripts.'
