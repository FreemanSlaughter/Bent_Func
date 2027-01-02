#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -march=native -O3 phasecore672.cpp -o "$tmp/phase"
g++ -std=c++17 -march=native -O3 corecuts672.cpp -o "$tmp/cuts"
g++ -std=c++17 -march=native -O3 -shared -fPIC extra_t672.cpp -o "$tmp/extra.so"
g++ -std=c++17 -march=native -O3 -shared -fPIC corevolume672.cpp -o "$tmp/finish.so"
cd "$tmp"
python3 "$src/check_phasecore672.py" "$@"
