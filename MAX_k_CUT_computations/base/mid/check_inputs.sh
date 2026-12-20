#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
(cd mid_entry && sh verify.sh)
(cd entry_du && python dual.py > current.csv && cmp full.csv current.csv)
(cd mid_width && python replay.py)
sh mid_local/verify.sh
echo 'All intermediate data checks passed.'
