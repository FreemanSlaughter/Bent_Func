#!/bin/bash
# Reruns the checker of the case eps=0 in top9_even2.md and compares with the stored transcript.
set -euo pipefail
cd "$(dirname "$0")"
start=$(date +%s)
out=$(mktemp)
python3 -B check_top9_even2_eps0.py > "$out"
diff "$out" top9_even2_eps0_checks.txt
rm -f "$out"
echo "top9_even2_eps0: transcript reproduced in $(( $(date +%s) - start )) s"
