#!/usr/bin/env bash
# Replay the new ten-coordinate exclusions, starting from the existing lists.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
for step in dc factorbound twovol cross smallcross; do
    bash "verify_${step}704.sh"
done
python3 check_coverage704.py
