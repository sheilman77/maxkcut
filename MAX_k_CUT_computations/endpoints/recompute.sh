#!/bin/bash
# Full additional comparisons. First read README.md on the preceding papers.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE FIVETABLES
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
(cd prior/proofs/ratios && python3 ratios.py > regenerated.csv && cmp ratios.csv regenerated.csv)
bash prior/disagreement/run.sh
bash prior/five/run.sh
bash prior/local_radii/check.sh
bash prior/local_radii/addendum/verify.sh
bash prior/local_radii/bridge5/check.sh
(cd prior/local_radii/cubic678 && python3 cubic678.py)
bash prior/local_radii/bridge6/check.sh
bash prior/local_radii/bridge7/check.sh
bash nine/replay.sh
bash eight/replay.sh
(cd six && bash run.sh)
bash seven/replay.sh
python3 transitions.py
