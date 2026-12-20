#!/usr/bin/env bash
# Run in a disposable directory. The inputs and sources in this tree stay unchanged.
set -euo pipefail
unset PYTHONOPTIMIZE PYTHONPATH FIVETABLES
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
src=$(cd "$(dirname "$0")" && pwd)
cd "$src"
[[ $# -le 1 ]] || exit 2
case "${1:-summary}" in
    summary|extensions|full) mode=${1:-summary} ;;
    *) echo 'Usage: bash verify.sh [summary|extensions|full]' >&2; exit 2 ;;
esac
python3 -c 'import numpy, scipy, flint, sys; print(sys.version, numpy.__version__, scipy.__version__, flint.__version__); sys.exit(0 if __debug__ else 1)'
if [[ -f SHA256SUMS ]]; then sha256sum --check --quiet SHA256SUMS; fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
end="$tmp/endpoints"
base="$tmp/base"
cp -R base endpoints negative positive four verification Guide.tex ratios.csv "$tmp/"
cd "$tmp"
python3 base/tables.py
(cd verification/width && python3 comparison.py)
(cd base/ratios && python3 ratios.py >replayed.csv && cmp ratios.csv replayed.csv)
(cd verification && python3 independent_ratios.py >replayed.csv && cmp ratios28.csv replayed.csv)
echo 'Both ratio calculations passed.'
check_profiles() (
    if [[ "$mode" == full ]]; then
        echo 'Recomputing the endpoint certificates.'
        bash "$base/verify.sh"
        (cd negative/k16plus/tables; while IFS= read -r -d '' file; do cmp "$file" "$base/$file"; done < <(find . -type f -print0))
        bash "$end/prior/proofs/replay.sh"
        bash "$end/recompute.sh"
        bash "$end/seven/replay.sh" final
    else
        echo 'Using saved endpoint inputs.'
        cp -R negative/k16plus/tables/. "$base/"
        bash "$end/prior/proofs/replay.sh" summary
        bash "$end/quick.sh"
    fi
    echo 'Checking the negative global estimates.'
    (cd negative/k56 && python3 verify.py)
    (cd negative/k789 && python3 verify.py "$end")
    (cd negative/k1015 && python3 verify.py "$end/prior/proofs")
    python3 negative/moments/first_moment.py negative "$end"
    for job in entry51 cross51 cross16 bridge16 stronger; do
        python3 "negative/k16plus/$job.py" "$base"
    done
    echo 'Checking the positive global estimates.'
    (cd positive/k56 && python3 positive56.py ../degree/envelope.py)
    (cd positive/k789 && python3 shifted.py && python3 shape.py "$end")
    (cd positive/k1015 && python3 quadratic.py && python3 weighted.py && python3 balanced.py "$end/prior/proofs" ../degree)
)
check_four() (
    bash four/run.sh
    bash four/run_positive.sh
)
if [[ "$mode" == extensions && ${PARALLEL:-0} == 1 ]]; then
    echo 'Running independent checks in parallel.'
    jobs=()
    for check in check_profiles 'bash negative/local/verify.sh' 'bash positive/local/verify.sh' 'bash positive/k3/verify.sh' check_four; do
        echo "Starting $check"
        case "$check" in
            *local*) bash "${check#bash }" "$end" & ;;
            *k3*) bash positive/k3/verify.sh & ;;
            *) "$check" & ;;
        esac
        jobs+=("$!")
    done
    rc=0
    for job in "${jobs[@]}"; do
        wait "$job" || rc=1
    done
    [[ "$rc" == 0 ]] || { echo 'A check failed.' >&2; exit 1; }
else
    check_profiles
    if [[ "$mode" != summary ]]; then
        echo 'Checking the local comparisons and the three- and four-label arguments.'
        bash negative/local/verify.sh "$end"
        bash positive/local/verify.sh "$end"
        bash positive/k3/verify.sh
        check_four
    fi
fi
echo "All requested comparisons passed ($mode)."
