#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
: "${PYTHON:=python3}"
if [ $# -ne 2 ]; then echo 'Pass path to endpoint ratios.csv and path to the verified k7 profile folder.' >&2; exit 2; fi
cmp "$1" ratios.csv
bash regenerate.sh
"$PYTHON" entry.py "$2"
bash extra.sh
"$PYTHON" improve7.py "$2"
"$PYTHON" strong7.py "$2"
