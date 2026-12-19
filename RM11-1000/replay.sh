#!/bin/sh
# Replay the heuristic separately from the integer checks in run.sh.
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
mkdir -p build
g++ -O3 -std=c++20 -march=native extensions.cpp -o build/extensions
build/extensions 600 100000 > build/replay.txt 2> build/first-hits.txt
python3 -B audit_search.py build/replay.txt
diff -u search.txt build/replay.txt
diff -u first-hits.txt build/first-hits.txt
printf 'All 21 search logs and the first hit match.\n'
