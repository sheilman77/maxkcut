#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
: "${PYTHON:=python3}"
out=$(mktemp)
trap 'rm -f "$out"' EXIT
for row in x8 y8 c108; do
  "$PYTHON" tables.py "$row" > "$out"
  cmp "$out" "$row.log"
  echo "verified $row.log"
done
