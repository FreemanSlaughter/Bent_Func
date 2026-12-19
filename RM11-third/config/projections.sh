#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B audit.py
python3 -B six_check.py
python3 -B seven_check.py
python3 -B model9.py
python3 -B eleven.py
