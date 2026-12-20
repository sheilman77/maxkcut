#!/usr/bin/env bash
set -euxo pipefail
cd "$(dirname "$0")"
python -c 'import flint, sys
if not __debug__: sys.exit("Run with Python assertions enabled.")
print(flint.__version__)'
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
(cd entry && sh verify.sh)
python uniform_bad.py
python uniform_cross.py
(cd width && python high_width.py fresh && python check_high.py fresh)
python bridge.py
python infinity_check.py
