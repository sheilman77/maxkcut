#!/usr/bin/env bash
set -euo pipefail
prior="$(cd "$1/prior/local_radii" && pwd)"
source_dir="$(cd "$(dirname "$0")" && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LC_ALL=C
unset PYTHONOPTIMIZE FIVETABLES PYTHONPATH
tmp_dir="$(mktemp -d)"
trap 'rm -rf -- "$tmp_dir"' EXIT
cd "$tmp_dir"
mkdir cert angular
cxx=(g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off)
cp "$source_dir"/cert/{grid,unif}.py cert/
cp "$prior"/cert/{limits,verify,tails,fresh,twoangular,certify_g}.py cert/
cp "$prior"/cert/{edge,fine}.cpp cert/
cp "$source_dir"/angular/{params,support,proof}.py "$source_dir"/angular/bridge.cpp angular/
cp "$prior"/bridge6/tables.py angular/
cd cert
for part in edge fine;do "${cxx[@]}" "$part.cpp" -o "$part";done
python3 certify_g.py {5..15}
python3 twoangular.py 5
python3 fresh.py {5..15}
python3 grid.py {5..15}
cd ../angular
"${cxx[@]}" bridge.cpp -o bridge
python3 tables.py normtables scoretables
for k in -8 -9 5 6 7 8 9;do
    echo "Testing k argument $k"
    python3 support.py "$k"
    python3 proof.py "$k"
    python3 proof.py "$k" verify
done
echo "Uniform local and intermediate tests passed."
