#!/usr/bin/env bash
# The full orbit enumerations can take minutes per model. Pass individual IDs to select.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -march=native -std=c++17 gen_t672.cpp -o "$tmp/gen"
g++ -O3 -march=native -std=c++17 cuts_t672.cpp -o "$tmp/cuts"
g++ -O3 -march=native -std=c++17 screen_t672.cpp -o "$tmp/screen"
g++ -O3 -march=native -std=c++17 -fPIC -shared finish_t672.cpp -o "$tmp/direct.so"
cd "$tmp"
if [[ $# -eq 0 ]]; then set -- 21 23 9 4 22 10 16; fi
declare -A stages=(
  [b14]="1182272 1103830 614196 619"
  [b21]="336394 305835 260742 1048"
  [b23u]="1141948 912903 275 0"
  [4]="1969751 1811599 1226158 3598"
  [9]="685703 631511 402254 1983"
  [10]="3868226 3623209 2372346 12349"
  [16]="1113325 1112382 1034221 136"
  [21]="1577758 1463390 693683 141"
  [22]="1158642 1051038 762162 365"
  [23]="228475 216150 129870 69"
)
for id; do
  opts=()
  case "$id" in
    b14) f=771 ;;
    b21) f=769 ;;
    b23u) f=257; opts=(--unused) ;;
    4) f=67 ;;
    21) f=75 ;;
    23) f=-2 ;;
    9|10|22|16) f=73 ;;
    *) exit 1 ;;
  esac
  python3 "$src/prepare_t672.py" "$id"
  ./gen "$f" "${opts[@]}" <"gen$id.in" 2>counts | ./screen "h$id" >"left$id" 2>stats
  tail -1 counts
  cat stats
  [[ $(cat stats) == "stages ${stages[$id]}" ]]
  if [[ $id == b23u ]]; then [[ ! -s "left$id" ]]; continue; fi
  python3 "$src/check_high_t672.py" "$id"
done
