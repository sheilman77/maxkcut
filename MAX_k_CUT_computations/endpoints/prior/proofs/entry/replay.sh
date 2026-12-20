#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
: "${PYTHON:=python}"
"$PYTHON" width.py 15 14 13 12 > check.log
cmp check.log all.log
for j in 3 5; do "$PYTHON" finewidth.py "$j" > check.log; cmp check.log "w$j.log"; done
"$PYTHON" entry.py
rm check.log
