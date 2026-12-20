#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
: "${PYTHON:=python3}"
if [ $# -ne 1 ]; then echo "Pass path to the endpoint ratios.csv" >&2; exit 2; fi
cmp "$1" ratios.csv
"$PYTHON" check9.py ratios.csv
out=$(mktemp)
trap 'rm -f "$out"' EXIT
for row in x9 bridge9 c115; do
  "$PYTHON" tables.py "$row" > "$out"
  cmp "$out" "$row.log"
  echo "verified $row.log"
done
"$PYTHON" entry.py
