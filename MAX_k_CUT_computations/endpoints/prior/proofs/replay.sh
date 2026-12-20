#!/bin/bash
set -euo pipefail
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHON=python3
if [ "$#" -eq 0 ]; then
   (cd ratios && python3 ratios.py >computed.csv && cmp computed.csv ratios.csv)
   (cd kernel && python3 check.py && cmp basic.csv ../entry/basic.csv && cmp low.csv ../entry/low.csv && cmp shift.csv ../final/shift.csv)
   bash entry/replay.sh
   (cd slopes && python3 verify_price.py)
   (cd cross && python3 certify_cross.py && python3 joint_ten.py)
   (cd local && python3 combine.py)
   (cd final && python3 fine.py 1.26 12 >check.txt && cmp check.txt fine126.txt)
   bash line/run.sh
   (cd final && python3 replay.py)
   (cd lower/final && python3 replay.py && bash extras.sh)
   bash lower/replay.sh
   bash ten/replay.sh
elif [ "$#" -eq 1 ] && [ "$1" = summary ]; then
   (cd lower/final && python3 local11.py)
   (cd ten/final && python3 glob10.py 10 .37 && python3 case10.py .37 full)
else
   echo "Use bash replay.sh or bash replay.sh summary" >&2
   exit 2
fi
(cd final && python3 finish.py && python3 local12.py)
echo "All requested comparisons passed."
