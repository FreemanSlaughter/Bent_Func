#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
build=$(mktemp -d)
trap 'rm -f "$build/check"; rmdir "$build"' EXIT
for name in quartic10 bal_line balplane uvrefine bal3 full1088 fullq1088; do
  echo "Checking $name.cpp"
  g++ -std=c++17 -march=native -O3 "check_$name.cpp" -o "$build/check"
  "$build/check" 2>&1 | sed 's/ *$//'
done
for name in phase10 split10; do
  echo "Checking $name.py"
  python3 "check_$name.py"
done
