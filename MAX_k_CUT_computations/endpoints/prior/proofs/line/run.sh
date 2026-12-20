#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python3 certify.py
python3 tables.py
g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off line.cpp -o verify_line
./verify_line
