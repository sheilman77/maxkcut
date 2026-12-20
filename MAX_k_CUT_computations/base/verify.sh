#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
python -c 'import sys; sys.exit("Enable assertions") if not __debug__ else None'
python3 -c 'import sys; sys.exit("Enable assertions") if not __debug__ else None'
for dir in four big above mid; do
    echo "Checking $dir"
    bash "$dir/run_all.sh"
done
python local/hess.py
python ratios/ratios.py >ratios/replay.csv
cmp ratios/ratios.csv ratios/replay.csv
python tables.py
echo 'All verification runs passed.'
