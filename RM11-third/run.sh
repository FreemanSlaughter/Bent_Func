#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
mkdir -p build
check() {
    section=$1
    expected=$2
    shift 2
    echo "Checking $section/$expected"
    (cd "$section" && "$@") > "build/$section-$expected"
    diff -u "$section/$expected" "build/$section-$expected"
    cat "build/$section-$expected"
}
check config models.txt python3 -B base.py
check config cut_results.txt sh run_cuts.sh
check config checked.txt sh projections.sh
check fourteen checked.txt sh run.sh
check allodd checked.txt python3 -B pencil.py
check local local25.txt python3 -B local25.py
check search direct.txt python3 -B direct.py
check search audit.txt python3 -B audit.py
check orbits checked.txt sh run.sh
echo "All checks passed."
