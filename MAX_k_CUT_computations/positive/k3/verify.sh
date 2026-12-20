#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
g++ -std=c++17 -O3 -fno-fast-math -frounding-math -ffp-contract=off -fno-associative-math verify.cpp -o "$work/check"
python3 checksum.py
python3 sm2.py
python3 full.py "$work/check"
sh upper/verify.sh
