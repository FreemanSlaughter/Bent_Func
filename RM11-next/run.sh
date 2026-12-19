#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
mkdir -p build
check_output() {
    section=$1
    expected=$2
    shift 2
    echo "Checking $section"
    (cd "$section" && "$@") > "build/$section.out"
    diff -u "$section/$expected" "build/$section.out"
    cat "build/$section.out"
}
check_output family checked.txt python3 -B family.py
check_output search audit.txt python3 -B audit.py
check_output layers layers.txt python3 -B layers.py
check_output rankfour checked.txt python3 -B check_rank4.py
check_output oddsets checked.txt sh run.sh
check_output branches rows.txt python3 -B rows.py
check_output allodd checked.txt python3 -B block.py
check_output symmetry checked.txt sh check.sh
echo "All checks passed."
