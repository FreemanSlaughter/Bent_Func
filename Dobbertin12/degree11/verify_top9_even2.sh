#!/bin/bash
# Reruns the checker of top9_even2.md and compares with the stored transcript.
set -euo pipefail
cd "$(dirname "$0")"
start=$(date +%s)
out=$(mktemp)
python3 -B check_top9_even2.py > "$out"
diff "$out" top9_even2_checks.txt
rm -f "$out"
echo "top9_even2: transcript reproduced in $(( $(date +%s) - start )) s"
