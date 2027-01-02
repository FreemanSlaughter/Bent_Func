#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
for name in directions920 edge920 even720 zero912 odd904 even904
do
    python3 "check_${name}.py" | diff -u "${name}_checks.txt" -
    printf '%s passed\n' "$name"
done
