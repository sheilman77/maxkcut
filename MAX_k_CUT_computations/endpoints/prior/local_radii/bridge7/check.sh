#!/usr/bin/env bash
set -euo pipefail
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -o bridge bridge.cpp
python3 tables.py normtables scoretables
python3 support.py
python3 quartic.py
python3 proof.py
python3 proof.py verify
