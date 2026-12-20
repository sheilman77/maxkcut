# Four Gaussian cells

This directory contains two computer-assisted comparisons. Both cover fractional partitions in every finite dimension. The reference partition chooses the largest of four tetrahedral scores.

| Manuscript | Correlations | Hypothesis | Conclusion |
|---|---|---|---|
| Chapter N4 | −1/3 ≤ ρ < 0 | Arbitrary cell masses | The tetrahedron minimizes agreement |
| Chapter P4 | 0 < ρ ≤ 2/25 | Each mass is 1/4 | The tetrahedron maximizes agreement |

Both comparisons include a quantitative gap and characterize equality. At negative correlation the lower bound on the agreement gap includes (1 + 3ρ)² times the sum of squared deviations of the four masses from 1/4. The positive result covers a limited interval. The supplied endpoint argument is included in Chapter T. It gives the analytic lemmas, spatial quadrature error bounds and matrix conventions used by the two extensions.

## Reproduction

Use Python 3.10 or later with NumPy, SciPy and python-flint. The negative run also needs GNU C++ with C++20 support on an IEEE binary64 platform supporting signed 128-bit integers. Keep assertions enabled and preserve the floating-point options in the shell script. The verification machine used Python 3.12.16, GNU C++ 14.2.0, NumPy 2.3.5, SciPy 1.17.0 and python-flint 0.9.0.

From this directory run either command independently. Each regenerates the tables it needs. Run them in sequence if using the same directory, since both write generated files into code/.

    bash run.sh
    bash run_positive.sh

The negative run checks all 5,808 affine price rows, the original eight polynomial support bounds and 104 additional bounds. It verifies 14 rank comparisons, 38,682 leaf inequalities, two sets of 36 Bernstein controls for linear prices, plane Gram tables at four nodes, 192 matrix tests of dimension 840, and four rational scalar subdivisions. A single-threaded run may take tens of minutes.

The positive run checks the same affine price input, a new 2,777-leaf tree, a scalar Gaussian halfspace bound, a reflected plane table, 4 compression and 48 reduced matrix tests, and a 55-rectangle scalar comparison. It reuses the rank test at Bernstein index one.

The tree witnesses and polynomial coefficients are rational data. Every required support bound and subdivision is checked. Floating-point solves only propose the charge matrices and dyadic factors for a directed matrix residual test. The polynomial support integration uses the separate binary64 error allowance from the endpoint manuscript. No linear or semidefinite optimization solver is needed for replay.

## Contents and provenance

The supplied four-label endpoint package provided the data in code/coefficients.json, code/closed_tree.txt, code/plane_caps128.json and the three code/T70*.json files, together with their original helper routines. The negative extension adds the scripts for coefficientwise comparison, uniform prices, plane interpolation and interval matrix testing. The positive extension supplies its additional data and scripts in positive/. The corresponding arguments are in Chapters N4 and P4.

The scripts regenerate their numerical tables and never read the logs as proof inputs. The file verification/README.md describes the recorded runs.
