#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -std=c++17 gen664.cpp -o "$tmp/gen"
g++ -O3 -std=c++17 -march=native spec664.cpp -o "$tmp/spec"
g++ -O3 -std=c++17 -march=native -shared -fPIC high640pairs.cpp -o "$tmp/pair.so"
"$tmp/gen" >"$tmp/masks.txt" 2>"$tmp/gen.log"
diff -u phase664gen_checks.txt "$tmp/gen.log"
tail -1 "$tmp/gen.log"
"$tmp/spec" <"$tmp/masks.txt" >"$tmp/spec.txt" 2>"$tmp/spec.log"
cat "$tmp/spec.log"
python3 check_664.py "$tmp"
