#!/usr/bin/env bash
# Check the generating actions using finite differences on all 29 inputs.
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 -DGENERATORS cubictop704.cpp -o "$tmp/generators"
g++ -std=c++17 -O1 -mbmi2 -fsanitize=undefined -fno-sanitize-recover=all check_fp704.cpp -o "$tmp/check"
awk '$1==11' boundary704_models.txt high704_models.txt | "$tmp/generators" > "$tmp/input"
while IFS= read -r row; do
    "$tmp/check" <<< "$row" || { cat "$tmp/flags" >&2; exit 1; }
done < "$tmp/input" > "$tmp/results" 2> "$tmp/flags"
awk '{n+=$1} END{print NR,"models,",n,"substitution checks"; if(NR!=29 || n!=92430)exit 1}' "$tmp/results"
