#!/bin/sh
set -eu
cd "$(dirname "$0")"
tempdir=$(mktemp -d)
trap 'rm -rf "$tempdir"' EXIT
python3 global7.py 7 .58
python3 centered7.py
python3 group8.py "$tempdir" rows7.csv
for row in a1 a2 a3; do cmp "$tempdir/$row.json" "tables/$row.json"; done
python3 finer.py 1.03 7 > "$tempdir/fine103.txt"
cmp "$tempdir/fine103.txt" fine103.txt
