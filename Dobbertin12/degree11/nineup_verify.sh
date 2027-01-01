#!/bin/bash
# Verification of nineup.md.  Run: bash nineup_verify.sh          (standard library only, about two seconds)
#                                  bash nineup_verify.sh --gen    (also regenerates nineup.json; needs numpy, scipy, highspy)
set -e
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
if [ "$1" = "--gen" ]; then
  echo "== python3 nineup_gen.py (writes nineup.json)"
  python3 nineup_gen.py
  echo "== python3 nineup_gen.py ablate"
  python3 nineup_gen.py ablate
  echo "== python3 nineup_gen.py evensign"
  python3 nineup_gen.py evensign
fi
echo "== python3 nineup_check.py"
python3 nineup_check.py
echo "== python3 nineup_check.py --selftest"
python3 nineup_check.py --selftest
