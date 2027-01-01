#!/usr/bin/env bash
# Accept any tags from nine688_checks.txt. No argument replays all rows.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
cc=(g++ -O3 -std=c++17 -march=native)
"${cc[@]}" cuts_t672.cpp -o "$tmp/cuts"
"${cc[@]}" gen_t672.cpp -o "$tmp/gen"
"${cc[@]}" screen_nine688.cpp -o "$tmp/screen"
"${cc[@]}" -shared -fPIC punct688.cpp -o "$tmp/punct.so"
cd "$tmp"
python3 "$src/verify_moments688.py"
if [[ $# -eq 0 ]]; then mapfile -t tags < <(awk 'NR>1{print $1}' "$src/nine688_checks.txt"); set -- "${tags[@]}"; fi
for tag; do
    read -r name flag total spectral pairs mom punct der rest < <(awk -v v="$tag" '$1==v' "$src/nine688_checks.txt")
    [[ $name == "$tag" && $rest == 0 ]]
    python3 "$src/prepare_nine688.py" "$tag"
    ./gen "$flag" <"gen$tag.in" 2>counts | ./screen "h$tag" >"left$tag" 2>stages
    grep -Fx "all cases $total" counts
    grep -Fx "stages $total $spectral $pairs" stages
    python3 "$src/post_nine688.py" "$tag" | tee post
    grep -Fxq "$tag $pairs $mom $punct $der $rest" post
done
