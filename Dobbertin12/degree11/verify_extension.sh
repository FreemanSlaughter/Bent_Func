#!/usr/bin/env bash
set -euo pipefail
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
build=$(mktemp -d)
trap 'rm -f "$build"/{dep1088,space1088,pairj1088,detail,plane}; rmdir "$build"' EXIT
echo "Restricting the initial screen to a full polar span of dimension two"
g++ -std=c++17 -O3 -march=native -DPLANE_ONLY check_cubic1024.cpp -o "$build/plane"
python3 check_cubic1024.py | "$build/plane" | awk '{print} END {if (NR!=10) exit 1}'
echo "Checking scalar8.py"
python3 check_scalar8.py
echo "Checking span8.py"
g++ -std=c++17 -O3 -march=native -DDETAIL_M2 check_cubic1024.cpp -o "$build/detail"
python3 check_cubic1024.py | "$build/detail" | python3 check_span8.py
echo "Checking plane_end.py"
python3 check_plane_end.py
for name in dep1088 space1088 pairj1088; do
    echo "Checking $name.cpp"
    g++ -std=c++17 -O3 -march=native "check_$name.cpp" -o "$build/$name"
    "$build/$name"
done
echo "Checking off1088.py"
python3 check_off1088.py
echo "Checking planeoff1088.py"
python3 check_planeoff1088.py
echo "Residual rank six on a varying plane"
python3 - <<'PYTHON'
from check_mv8 import main
rows=[(j,row) for j in (0,1) for row in main(2,3,1,j,0)]
assert len(rows)==19
for j,row in rows:print(j,row)
PYTHON
echo "Rank-eight extension finite checks completed."
