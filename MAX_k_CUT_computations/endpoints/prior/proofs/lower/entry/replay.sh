#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
: "${PYTHON:=python}"
"$PYTHON" width.py 11 10 > check.log
cmp check.log all.log
for j in 3 5; do "$PYTHON" finewidth.py "$j" > check.log; cmp check.log "w$j.log"; done
"$PYTHON" center.py 1.04 10 > check.log; cmp check.log c104.log
"$PYTHON" fine.py 1.26 10 > check.log; cmp check.log fine126.txt
"$PYTHON" entry.py
rm check.log
