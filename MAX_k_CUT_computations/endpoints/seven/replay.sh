#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE
mkdir -p logs
step() {
 case "$1" in
  kernel) cd kernel; python3 checkR.py ../../prior/proofs/ratios/ratios.csv; python3 checkInd.py; python3 checkDyn.py ;;
  entry) cd entry; bash replay.sh ../../prior/proofs/ratios/ratios.csv ../kernel ;;
  global) cd final; for x in t71.ucsv t71.json r730.json;do cmp "$x" "../kernel/$x"; done; bash global7.sh ;;
  final) cd final; python3 global7.py 7 .58 ;;
  *) exit 2 ;;
 esac
}
if [[ $# == 0 ]]; then set -- kernel entry global; fi
for job in "$@";do (step "$job") > "logs/$job.log" 2>&1;echo "$job passed";done
