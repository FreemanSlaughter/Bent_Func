#!/usr/bin/env bash
# Reproduce the checks of nine648.md.  The second run is the control at weight 640.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 check_nine648.py
echo 'Control at 640'
python3 check_nine648.py 640 | grep -E '^(first|weight)'
echo 'Remaining types at 656'
python3 check_nine648.py 656 | grep -E '^(first|weight)'
