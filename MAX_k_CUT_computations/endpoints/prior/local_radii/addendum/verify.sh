#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export LC_ALL=C
# Run the parent directory's check.sh first.
python3 htab.py 160 20
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off hh.cpp -o hh
./hh 160 20 > hh.log
tail -n 1 hh.log
python3 hcheck.py
cd ../high
python3 ../addendum/cubic5.py
cd ../cert
python3 ../addendum/radius5.py
echo "Additional five-cell check passed."
