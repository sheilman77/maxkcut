#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
: "${PYTHON:=python3}"
if [ $# -ne 2 ]; then echo 'Pass path to endpoint ratios.csv and path to the verified k8 profile folder.' >&2; exit 2; fi
cmp "$1" ratios.csv
bash regenerate.sh
"$PYTHON" entry.py "$2"
