#!/bin/bash
set -euo pipefail
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -std=c++20 -ffp-contract=off -o bridge bridge.cpp
python3 tables.py
python3 extra.py
python3 arithmetic.py
python3 verify.py
