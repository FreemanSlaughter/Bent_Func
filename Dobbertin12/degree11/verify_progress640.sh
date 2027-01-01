#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
bash verify_base640.sh
bash verify_pencil640.sh
bash verify_high640.sh
bash verify_576quartic.sh
