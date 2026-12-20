# MAX-k-CUT and Gaussian simplex partitions

This repository contains the computational supplement for *Sharp Hardness for MAX-k-CUT and the Standard Simplex Conjecture* and separate numerical experiments for two research notes on negative correlation.

| To reproduce | Start here |
| --- | --- |
| Cut ratios, endpoint comparisons and interval estimates in the main manuscript | [MAX_k_CUT_computations](MAX_k_CUT_computations/README.md) |
| Tetrahedral second variation and changes of labels far from the origin | [Finite-label experiments](negative-simplex/README.md#finite-label-experiments) |
| Simplex agreement for up to $10^{20}$ labels | [Large-label experiments](negative-simplex/README.md#large-label-experiments) |

The main manuscript uses a combination of mathematical arguments and numerical bounds. The two later notes give analytic arguments. The new experiments illustrate their formulas and test implementations. They do not establish global simplex optimality.

## Quick start

Run from the repository root. The first command needs only Python 3.12 and the standard library.

~~~bash
python3 check.py
~~~

It verifies file hashes, 48 cut ratios, five finer enclosures, the scalar transitions for five through nine labels and 615 stored width comparisons. It uses the recorded inputs. It ends with `Saved-data checks passed.`

## Numerical runs

On little-endian x86-64 Linux with Bash, GNU coreutils and g++, use a virtual environment. Leave Python assertions enabled.

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r MAX_k_CUT_computations/requirements.txt
python check.py --notes
bash MAX_k_CUT_computations/verify.sh summary
~~~

- The first Python check with `--notes` adds 13 unit tests, regenerates 62 rows of numerical results in memory and compares them with the three reference CSV files. It independently estimates all 48 cut ratios by Gaussian quadrature.
- The Bash summary driver recomputes both cut ratio tables and checks global comparisons for both signs of correlation. It uses saved inputs for some calculations and works in a temporary copy. See the [run record](MAX_k_CUT_computations/CHECKS.md) and [summary output](MAX_k_CUT_computations/verification/summary-2026-12-19.log).
- For the longer runs, replace `summary` with `extensions` or `full`. See the [replay instructions](MAX_k_CUT_computations/README.md#numerical-replay) for compiler, storage and arithmetic assumptions. The full run can take hours. The independent four-label audit is a separate command.

The package was tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and python-flint 0.9.0. The [notes alone](negative-simplex/README.md) require only NumPy and SciPy. The computations run locally without network access once the dependencies are installed.

## Reading the results

The [section map](MAX_k_CUT_computations/README.md#where-to-find-each-computation) follows the AMS manuscript. Historical logs retain older chapter identifiers. The table excerpts, source files and saved numerical inputs are included. No LaTeX installation or external manuscript download is needed.

Keep the directory layout, the two checksum manifests and the tracked log files intact. The root manifest covers the experiment files, repository documentation and the inner manifest. The inner manifest covers the MAX-k-CUT supplement. If editing tracked files, run the relevant experiments directly while working. The checksum check reports changes to the distributed files.
