#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/code"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
python3 -c 'assert __debug__; import numpy,flint,scipy; print(numpy.__version__,flint.__version__,scipy.__version__)'
g++ -std=c++17 -O3 -march=native -fopenmp-simd -fPIC -shared polyext.cpp -o poly.so
g++ -std=c++20 -O3 -ftrapv scoregrid.cpp -o scoregrid
python3 reference.py
python3 affine.py coefficients.json
python3 bound.py
python3 bfields.py | tee bfields.log
python3 rank_ext.py
python3 bcompact.py
python3 scoredata.py 32 64
python3 score_ext.py
python3 plane_verify.py plane 128 1
python3 genzero.py
python3 genmid.py 60 85
python3 tgram.py
if [[ ${PARALLEL:-0} == 1 ]]; then
    tests=()
    for end in 60 85 95 100; do
        python3 op_ext.py "$end" &
        tests+=("$!")
    done
    status=0
    for pid in "${tests[@]}"; do
        wait "$pid" || status=1
    done
    [[ "$status" == 0 ]] || exit 1
    for end in 60 85 95 100; do test -s "charges-$end.json"; done
else
    python3 op_ext.py
fi
echo 'All uniform negative-correlation checks passed.'
