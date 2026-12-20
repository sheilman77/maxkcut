# Local Gaussian simplex comparison for 5–15 cells

Chapter L states a dimension-independent local theorem.

Run `bash check.sh` from this directory on an x86-64 Linux system with g++, Python 3, NumPy, and python-flint. The script builds its executables and tables in place. It runs a substantial interval subdivision and may take tens of minutes depending on the CPU. Leave assertions enabled and use the compiler flags in the script. The verification was developed with g++ 14.2, Python 3.12, NumPy 2.3.5, and python-flint 0.9.0.

- `high/line.json` gives the rational polynomial for the four-moment inequality.
- `high/tables.py`, `high/lines.py` and `high/solver.cpp` certify that inequality.
- `high/grams.py` and `high/cubic.py` bound the cubic chaos using orbit sums and interval Cholesky tests. The upper bounds in millionths are shared via `cert/limits.py`.
- `cert/certify_g.py`, `cert/twoangular.py` and `cert/fresh.py` generate the derivative and angular data.
- `cert/edge.cpp` and `cert/fine.cpp` sum the line estimates.
- `cert/tails.py` and `cert/verify.py` combine the estimates with fixed rational multipliers. The last eleven output rows list the parameters, the loss radius in millionths, and approximate diagnostics. The four consecutive diagnostics after the radius are the upper endpoint from the preliminary test, the odd-level estimate, the odd-level estimate plus trace, and the low-level factor. The last five entries are the rational multipliers. The actual tests precede rounding of the diagnostics.

Each proof component can also be rerun separately using the commands in `check.sh` with the corresponding working directory.

## Additional five-cell result

Chapter A strengthens the five-cell radius to **0.001300** by retaining part of the first Hermite level in the cubic Gram bound and treating all higher odd levels together. Its first theorem and checks adapt the companion odd-tail estimate. The final theorem uses the same normalization as the main paper. After the main verification, run `bash addendum/verify.sh`. The intermediate comparison in Chapter F5 covers `0.001300 ≤ D ≤ 0.01654`. Run `bash bridge5/check.sh` after the local and addendum checks.
