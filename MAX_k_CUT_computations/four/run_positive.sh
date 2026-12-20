#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/code"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
export PYTHONPATH="$PWD"
python3 -c 'assert __debug__; import numpy,flint,scipy; print(numpy.__version__,flint.__version__,scipy.__version__)'
python3 reference.py
python3 affine.py coefficients.json
python3 rank_ext.py
python3 ../positive/pos_far.py
python3 genzero.py
python3 genmid.py -30
python3 tgram.py
python3 ../positive/pos_operator.py
echo 'All four-cell positive checks passed through 2/25.'
