#!/usr/bin/env bash
# This is a long verification. Pass 'classification' or '584' for a shorter check.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
case ${1:-all} in
    all|classification|584|phases) ;;
    *) echo 'usage: bash verify_progress672.sh [all|classification|584|phases]' >&2; exit 2;;
esac
if [[ ${1:-all} == 584 || ${1:-all} == all ]]; then
    bash verify_end584.sh
    python3 check_ii576.py
    python3 check_iii576.py
    python3 check_iii512_labels.py
    python3 check_ii512.py
fi
if [[ ${1:-all} == classification || ${1:-all} == all ]]; then
    python3 pencil672.py
    python3 check_triples672.py
    bash verify_class672.sh
fi
if [[ ${1:-all} == phases || ${1:-all} == all ]]; then
    bash verify_pencil672.sh
    bash verify_p10_672.sh
    bash verify_t672.sh
    bash verify_t672.sh b14 b21 b23u
    bash verify_core672.sh
fi
