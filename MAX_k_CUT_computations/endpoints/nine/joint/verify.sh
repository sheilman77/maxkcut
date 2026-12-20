#!/bin/sh
set -eu
unset PYTHONOPTIMIZE
python3 angle2.py
if [ "$#" = 0 ]; then set -- 9 8; fi
for k; do
    python3 cert.py "$k"
    g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off "-DK=$k" bound.cpp -o "b$k"
    python3 test.py "$k"
done
