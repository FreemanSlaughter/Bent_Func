#!/usr/bin/env bash
set -euo pipefail
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
build=$(mktemp -d)
trap 'rm -f "$build"/{quartic8,rect8,plane1088,cubic1024,balvar8}; rmdir "$build"' EXIT
for name in quartic8 rect8 plane1088 balvar8 cubic1024; do
    echo "Checking $name.cpp"
    g++ -std=c++17 -O3 -march=native "check_$name.cpp" -o "$build/$name"
    if [[ "$name" == cubic1024 ]]; then
        echo "Checking cubic1024.py"
        python3 check_cubic1024.py | "$build/$name"
    else
        "$build/$name"
    fi
done
for name in twisted8 pencil8 rectangle8 iso1088 sixsign8 cubic8 const960 many960 pairvar8 constbal8 manybal8 cubic1088 const1088 mv8 three1088; do
    echo "Checking $name.py"
    python3 "check_$name.py"
done
echo "Rank-eight finite comparisons completed."
