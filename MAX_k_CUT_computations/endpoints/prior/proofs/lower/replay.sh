#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHON=python3 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for name in seed nonlinear rough bridge quad; do cmp "entry/$name.csv" "../kernel/$name.csv"; done
cmp final/shift.csv ../kernel/quad.csv
bash entry/replay.sh
(cd local && python3 combine.py)
(cd final && python3 fine.py 1.26 12 11 >check.txt && cmp check.txt fine126.txt)
(cd final && python3 local11.py)
