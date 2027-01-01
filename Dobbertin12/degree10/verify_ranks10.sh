#!/usr/bin/env bash
# Reproduce the calculations described in allranks10.md and rank4.md.
# Usage: bash verify_ranks10.sh | diff - ranks10_checks.txt
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
echo 'All parity ranks (allranks10.md)'
python3 check_ranks10.py
if [ -f check_rank4.py ]; then
  echo 'Hyperbolic parity rank four (rank4.md)'
  python3 check_rank4.py
fi
