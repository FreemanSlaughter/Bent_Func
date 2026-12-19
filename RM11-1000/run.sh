#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
mkdir -p build
check_output() {
    diff -u "$1" "$2"
    printf 'Matched %s\n' "$1"
}
python3 -B verify.py
python3 -B audit_paper.py > build/paper-audit.txt
check_output paper-audit.txt build/paper-audit.txt
sh examples.sh > build/examples.txt
check_output checked.txt build/examples.txt
g++ -std=c++17 -O2 distances.cpp -o build/distances
build/distances word1000.hex > build/distances.txt
check_output distances.txt build/distances.txt
python3 -B plane.py > build/plane.txt
check_output plane.txt build/plane.txt
g++ -std=c++20 -O3 -march=native catalog.cpp -o build/catalog
python3 -B catalog.py > build/incidence.dat
build/catalog < build/incidence.dat > build/catalog.txt
check_output catalog.txt build/catalog.txt
python3 -B verify_catalog.py
g++ -std=c++20 -O3 -march=native binary_catalog.cpp -o build/binary_catalog
python3 -B binary_matrix.py > build/binary_matrix.txt
build/binary_catalog < build/binary_matrix.txt > build/masks.txt
check_output masks.txt build/masks.txt
python3 -B binary_matrix.py build/masks.txt
python3 -B representatives.py
build/distances word1000-alt.hex > build/other.txt
check_output distances.txt build/other.txt
for task in equivalence stabilizer; do
    python3 -B "$task.py" > "build/$task.txt"
    check_output "$task.txt" "build/$task.txt"
done
python3 -B sections/pencil/pencil.py > build/pencil.txt
check_output sections/pencil/checked.txt build/pencil.txt
python3 -B sections/odd/odd.py > build/odd.txt
check_output sections/odd/checked.txt build/odd.txt
sh sections/four/run.sh > build/four.txt
check_output sections/four/checked.txt build/four.txt
g++ -std=c++20 -O3 -march=native sections/six/blocks.cpp -o build/blocks
build/blocks > build/six.txt
check_output sections/six/checked.txt build/six.txt
python3 -B sections/joint/shapes.py > build/joint.txt
check_output sections/joint/shapes.txt build/joint.txt
printf 'All integer checks passed.\n'
