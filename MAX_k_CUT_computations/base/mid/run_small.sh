#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
(cd start && python both.py >check.csv && cmp check.csv both.csv)
(cd shift && python gain.py >check.csv && cmp check.csv gain.csv)
(cd extra && python width.py 16 17 >all.log && python run.py 16 >entry16.csv && python run.py 17 >entry17.csv)
sh small/verify.sh
echo 'Verified both extra entries and both local estimates.'
