#!/bin/bash
# Verification of r10lp.md.  Run: bash verify_r10lp.sh          (standard library only, a few seconds)
#                                 bash verify_r10lp.sh --gen    (also reruns the generator; needs numpy, scipy, highspy)
set -e
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
echo "== python3 check_r10pairs.py (published table)"
python3 check_r10pairs.py
echo "== python3 r10lp_check.py (strengthened table, exact certificates)"
python3 r10lp_check.py
echo "== python3 r10lp_check.py --selftest (negative controls)"
python3 r10lp_check.py --selftest
echo "== python3 r10lp_sharp.py (the Gram floors are attained)"
python3 r10lp_sharp.py
if [ "$1" = "--gen" ]; then
  echo "== python3 r10lp_gen.py regress (rebuild the published LP, new exact certificates through the old verifier)"
  python3 r10lp_gen.py regress
  echo "== python3 r10lp_gen.py ablate (float optima, families added one at a time)"
  python3 r10lp_gen.py ablate
  echo "== python3 r10lp_gen.py floor66 (float optima, hypothetical sextic floors)"
  python3 r10lp_gen.py floor66
fi
