#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
for name in distinct ellfact layers constant elliptic_index elliptic_variation elliptic_two elliptic_constant elliptic_last triple triple_extra mixed triple_one triple_low tripmix; do
    echo "Checking $name"
    python3 "check_$name.py"
done
