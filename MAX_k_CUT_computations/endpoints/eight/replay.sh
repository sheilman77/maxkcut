#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE
mkdir -p logs
step() {
 case "$1" in
  kernel) cd kernel; python3 checkR.py ../../prior/proofs/ratios/ratios.csv; python3 checkInd.py; cmp g80.csv ../final/g80.csv; cmp g80.json ../final/g80.json ;;
  entry) cd entry; bash replay.sh ../../prior/proofs/ratios/ratios.csv ../kernel; python3 improve8.py ../kernel ;;
  joint) cd ../nine/joint; bash verify.sh 8 ;;
  coeff) cd local; cp local.csv saved.csv; python3 second.py; cmp saved.csv local.csv; rm saved.csv ;;
  global8) cd final; bash global8.sh ;;
  price) cd final; python3 price8.py ;;
  transfer) cd final; for j in 2 2.5 3; do python3 transfer.py "$j"; done ;;
  w10) cd final; python3 group8.py regenerated w10.csv; cmp regenerated/w10.json tables/w10.json ;;
  final) cd final; python3 global8.py 8 .40; python3 local8.py ;;
  *) exit 2 ;;
 esac
}
if [[ $# == 0 ]]; then set -- kernel entry joint coeff global8 price transfer w10 final; fi
for job in "$@"; do
  (step "$job") > "logs/$job.log" 2>&1
  echo "$job passed"
done
