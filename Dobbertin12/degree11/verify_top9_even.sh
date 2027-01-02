#!/bin/bash
# Reruns the checkers of the top9_even notes and compares with the stored transcripts.
set -euo pipefail
cd "$(dirname "$0")"
for name in even920 even912; do
    start=$(date +%s)
    out=$(mktemp)
    python3 -B "check_top9_${name}.py" > "$out"
    diff "$out" "top9_${name}_checks.txt"
    rm -f "$out"
    echo "top9_${name}: transcript reproduced in $(( $(date +%s) - start )) s"
done
