#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE FIVETABLES
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
(cd prior/local_radii/bridge5 && python3 verify.py)
(cd prior/local_radii/bridge6 && python3 proof.py verify)
(cd prior/local_radii/bridge7 && python3 quartic.py && python3 proof.py verify)
(cd six && python3 verify.py)
bash nine/replay.sh final
bash eight/replay.sh final
bash seven/replay.sh final
python3 transitions.py
