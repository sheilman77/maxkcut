#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
dest=$(mktemp -d)
trap 'rm -rf "$dest"' EXIT
python3 plus4.py "$dest" w.csv
python3 plus4.py "$dest" z.csv
for path in tables/w[0-9]*.json tables/z1.json; do cmp "$path" "$dest/$(basename "$path")"; done
echo "Verified seven additional width records."
