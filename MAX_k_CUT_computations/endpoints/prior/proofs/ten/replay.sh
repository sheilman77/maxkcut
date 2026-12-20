#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHON=python3 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cmp final/shift.csv ../kernel/extra.csv
(cd excess && bash verify.sh)
(cd local && python3 combine.py && cp local.csv strict.csv && python3 second.py)
(cd final && python3 fine.py 1.26 12 11 10 >check.txt && cmp check.txt fine126.txt)
(cd final && python3 glob10.py 10 .37 && python3 case10.py .37 full)
