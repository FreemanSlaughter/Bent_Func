#!/usr/bin/env bash
# Verify the top-down results of top11_rows.md.  Run from the degree11 directory.
# Needs Python 3 with NumPy (lemma test).  The certificate check uses the standard library and the archive
# files check_r10pairs.py and r10lp_check.py.  To regenerate top11.json run python3 top11_gen.py (needs highspy).
set -euo pipefail
cd "$(dirname "$0")"
python3 -B check_top11_lemmas.py 2027 12
python3 -B check_top11.py
