#!/usr/bin/env bash
# Runs every finite check of the stage described in progress648.md, about half an hour on one core.
set -euo pipefail
cd "$(dirname "$0")"
bash verify_nine648.sh
bash verify_656lo.sh
bash verify_656hi.sh
bash nineup_verify.sh
bash verify_584f.sh
bash verify_fixedrad.sh
bash verify_580.sh
bash verify_584v.sh
bash verify_r10lp.sh
bash ../degree10/verify_ranks10.sh
