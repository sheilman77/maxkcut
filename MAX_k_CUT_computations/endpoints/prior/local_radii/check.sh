#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export LC_ALL=C
unset PYTHONOPTIMIZE
cxx=(g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off)
cd high
python3 tables.py
"${cxx[@]}" solver.cpp -o solver
for n in 0 1 2 3; do
    for sg in -1 1; do
        ./solver "$n" "$sg"
    done
done
python3 cubic.py
cd ../cert
python3 certify_g.py {5..15}
python3 twoangular.py 5
python3 fresh.py {6..15}
for part in edge fine; do
    "${cxx[@]}" "$part.cpp" -o "$part"
done
python3 verify.py
echo "All local tests passed."
