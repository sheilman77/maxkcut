#!/bin/bash
set -eu
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 group8.py "$work" e2.csv
cmp "$work/e2.json" tables/e2.json
python3 finer.py 1.10 8 > "$work/fine110.txt"
cmp "$work/fine110.txt" fine110.txt
python3 centered.py
python3 global8.py 8 .40
