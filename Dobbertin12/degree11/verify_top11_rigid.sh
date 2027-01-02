#!/usr/bin/env bash
# Verify top11_rigid.md.  Run from the degree11 directory.  Needs Python 3 with NumPy for the lemma test only.
# 1. Random-data test of the 16-digit lemma (check_top11_rigid_lemma.py, imports check_top11_lemmas.py).
# 2. Exact check of top11_rigid.json together with top11_gap.json (check_top11_rigid.py, imports
#    check_top11_gap.py, r10lp_check.py and check_r10pairs.py), with negative controls.
# To regenerate top11_rigid.json run python3 top11_rigid_gen.py (needs highspy, about ten seconds).
set -euo pipefail
cd "$(dirname "$0")"
python3 -B check_top11_rigid_lemma.py 2027 12
python3 -B check_top11_rigid.py
