# Hermite tests and Gaussian width bounds

Chapter D gives the common signed Hermite estimate and the width and radial integration arguments. The sharp six-label calculation uses these estimates with the changes in Section 6 of Chapter F67, implemented in `../../six`.

## Earlier numerical bounds

The scripts in this directory reproduce earlier bounds on disagreement for five through nine cells. They are retained for reference and are independent of the sharp endpoint certificates.


Run `bash run.sh` in this directory. The tested environment has Python 3.12.16, NumPy 2.3.5, python-flint 0.9.0 and g++ 14.2.0. Use a compiler supporting signed 128-bit integers and a Python build with 64-bit signed integers in array type code q. Leave assertions enabled. Intermediate files are generated locally and require about 110 MB.

The script computes the width coefficients, constructs positive polynomial integration formulas, compiles the fixed-point integrator and checks the scalar inequalities. The data files give only rational choices of test fields and supporting planes. The proof does not assume any optimization succeeded.

The final lines list each integer k and the strict upper bound multiplied by 100,000,000. A line reporting all panels excluded finishes that case immediately. Otherwise the line also lists the remaining panel index range and the sign margin of the last rational comparison, displayed in floating point for convenience. An assertion failure or nonzero exit status invalidates a run.
