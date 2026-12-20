#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE
mkdir -p logs
step() {
  case "$1" in
   entry) cd entry; bash replay.sh ../../prior/proofs/ratios/ratios.csv; python3 strengthen.py ../kernel/r15.csv ;;
   kernel) cd kernel; python3 checkR.py ../../prior/proofs/ratios/ratios.csv; cmp r15.csv ../final/r15.csv ;;
   w10) cd final; python3 plus4.py regenerated w10.csv; cmp tables/w10.json regenerated/w10.json ;;
   y2) cd final; python3 group3.py regenerated y2.csv; cmp tables/y2.json regenerated/y2.json ;;
   line) cd line; python3 certify.py; python3 tables.py; g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off line.cpp -o verify_line; ./verify_line ;;
   joint) cd joint; bash verify.sh 9 ;;
   slopes) cd slopes; python3 price.py ;;
   coeff) cd local; cp local.csv saved.csv; python3 second.py; cmp local.csv saved.csv; rm saved.csv ;;
   lengths) cd final; python3 fine.py 1.26 9 > fine_new.txt; cmp fine126.txt fine_new.txt ;;
   final) cd final; python3 global9.py 9 .46; python3 run.py .46 ;;
   *) exit 2 ;;
  esac
}
if [[ $# == 0 ]]; then set -- kernel entry w10 y2 line joint slopes coeff lengths final; fi
for job in "$@"; do
  (step "$job") > "logs/$job.log" 2>&1
  echo "$job passed"
done
