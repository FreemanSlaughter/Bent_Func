#!/usr/bin/env bash
# Run from the degree11 directory. Needs Python 3.10+ and g++ with C++17.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
for target in support scan glue test; do
  g++ -O3 -std=c++17 -march=native "$here/level8_$target.cpp" -o "$target"
done
./support >points 2>counts
cat counts points
python3 "$here/level8_lift.py" >valid
cat valid
./scan 86 <valid
./glue 86 <valid | sed "s/ *$//"
./test <valid
