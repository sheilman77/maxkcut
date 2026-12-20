#!/usr/bin/env bash
set -euxo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
python3 -c 'assert __debug__; import numpy,flint,scipy;print(numpy.__version__,flint.__version__,scipy.__version__)'
python3 reference.py
bash global.sh
python3 scoredata.py 64
./scoregrid < score-grid-64.in > score-64.out
python3 plane_verify.py plane 128 1
python3 tgram.py
python3 certify.py
python3 reduce.py .0097
echo 'Complete.'
