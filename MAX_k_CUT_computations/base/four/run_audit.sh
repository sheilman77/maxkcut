#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
python3 -c 'assert __debug__'
python3 independent_operator.py
python3 independent_gram.py
python3 independent_scalar.py
python3 independent_pd.py
