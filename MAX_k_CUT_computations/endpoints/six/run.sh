#!/bin/bash
set -euo pipefail
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1
mkdir -p scratch
g++ -fno-fast-math -ffp-contract=off -O3 -std=c++17 measure.cpp -o scratch/measure
python3 radgrid.py 6
python3 -c 'import bound; bound.prepare(6)'
python3 precise.py
python3 combine.py
python3 gain.py scores
python3 gain.py .40 46 145 -2 3
python3 gain.py .43 52 136 -2 3
python3 gain.py .44 58 130 -2 3
python3 gain.py .46 66 122 -1 2
python3 verify.py
