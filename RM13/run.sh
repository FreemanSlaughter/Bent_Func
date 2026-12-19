#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B -c 'import sys; sys.exit(0 if sys.version_info >= (3, 10) and __debug__ else "Use Python 3.10+ with assertions enabled.")'
mkdir -p build
for step in paper_check verify lower switch nearby count words primitive mixed gram secondary ranks_audit rank_full audit
do
    python3 -B "$step.py" > "build/$step.actual"
    diff -u "$step.txt" "build/$step.actual"
    printf '%s\n' "PASS $step"
done
