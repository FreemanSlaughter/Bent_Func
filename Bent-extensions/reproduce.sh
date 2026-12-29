#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
build=$(mktemp -d)
trap 'rm -f "$build/count8" "$build/confirm8" && rmdir "$build"' EXIT
for name in verify8_cubic verify_extensions check_pairs quadratic14 reduction quartic_check; do
    echo "Checking $name"
    python3 "$name.py" | diff -u "$name.txt" -
done
for name in count8 confirm8; do
    echo "Checking $name"
    g++ -std=c++17 -Wall -Wextra -pedantic -O3 "$name.cpp" -o "$build/$name"
    "$build/$name" | diff -u "$name.txt" -
done
echo "All results match the reference output."
