#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python -c 'import flint, sys
if not __debug__: sys.exit("Run with Python assertions enabled.")
print(flint.__version__)'
bash check_inputs.sh
bash run_small.sh
python finish.py
echo 'All comparisons in Part VI passed.'
