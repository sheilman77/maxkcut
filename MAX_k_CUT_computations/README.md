# Sharp Hardness for MAX-k-CUT and the Standard Simplex Conjecture

Computational supplement to Steven Heilman's manuscript, December 2026. Section numbers follow the AMS version. Older identifiers are retained in the historical records.

The archive contains the Python, C++ and shell sources, saved numerical inputs, certificates, ratio tables and verification logs. The scripts use relative paths. Keep this directory together and run the commands below from its root.

## Quick check without numerical packages

On Linux, with Python 3 and GNU coreutils, run

    sha256sum --check --quiet SHA256SUMS
    python3 -B base/tables.py
    python3 -B endpoints/transitions.py
    (cd verification/width && python3 -B comparison.py)

These commands check the files, the printed ratio tables, the final scalar comparisons for five through nine labels and the 615 stored width comparisons. They use the saved data. To check source syntax, including the C++ files, run

    python3 -B verification/sources.py

## Numerical replay

Use little-endian x86-64 Linux, Python 3.12, Bash, GNU coreutils and GNU g++ with C++17, C++20 and 128-bit integer support. Keep assertions enabled, use IEEE binary64 round-to-nearest arithmetic, and retain the compilation flags in the scripts. The checks rely on the stated rounding and error bounds.

Create a virtual environment alongside the extracted directory. The pinned packages are NumPy 2.3.5, SciPy 1.17.0 and python-flint 0.9.0.

    python3 -m venv ../max_k_cut_env
    source ../max_k_cut_env/bin/activate
    python -m pip install -r requirements.txt
    bash verify.sh summary

The driver checks SHA256SUMS and works in a temporary copy. Choose a TMPDIR with several gigabytes free and permission to execute local programs. A successful run exits with status zero and prints "All requested comparisons passed" with the selected mode.

| Command | Scope |
| --- | --- |
| bash verify.sh summary | Recalculate the two ratio tables. Check the saved width data, endpoint comparisons and global estimates for both signs of correlation. |
| bash verify.sh extensions | Add the local comparisons, three-label checks and four-label interval calculations. Use PARALLEL=1 before this command to run independent groups in parallel. |
| bash verify.sh full | Also regenerate the main endpoint and baseline tables, including the four-label endpoint, and compare the large-label inputs. Allow several hours. |

## Where to find each computation

| Manuscript | Directory or file |
| --- | --- |
| §1.1 (R), cut ratios for k = 4 through 51, width 10⁻¹⁵ | ratios.csv and base/ratios/ |
| §1.2 (Q), independent calculation for k = 5 through 9, width 10⁻²⁸ | verification/ratios28.csv and verification/independent_ratios.py |
| §§2.1–2.4 (D, L, A, E), shared estimates and k = 10 through 15 | endpoints/prior/ |
| §§2.5–2.9 (F9, F8, F, F5, F67), k = 5 through 9 | endpoints/ and its README.md |
| §3.1 (B), k = 16 and above | base/mid/, base/big/, base/above/ and verification/width/ |
| §4.1 (T), four-label endpoint | base/four/ |
| §§4.2–4.3 (N4, P4), four-label intervals | four/ |
| §5, negative-correlation bounds and first moments | negative/ |
| §6, three labels, balanced positive correlations and local estimates | positive/ |
| §7.1 (K), large-label computations for both signs | negative/k16plus/ |

Guide.tex and base/notes/Exact_Thresholds.tex are table excerpts from the manuscript used by base/tables.py. They contain the input rows for verification. No LaTeX installation is needed.

## Separate four-label audit

Subdirectory scripts can overwrite working files. Run these commands in a fresh, disposable copy. The first command below enters the correct subdirectory from the root of that copy.

    cd base/four
    bash run_all.sh
    PARALLEL=1 bash run_audit.sh

The first run creates the intermediate files plane_exact128_1.json, plane_extra.json and tgram.json. The separate audit uses the regenerated inputs. Its scope is described in base/four/AUDIT.md. It is outside the three top-level modes.

## Verification records

VERIFICATION.md and verification/revision/ preserve the historical runs and their limitations. Earlier page numbers there refer to earlier manuscript editions. The endpoint comparison for k = 5 through 9 appears in “Guide to the proofs”. See [CHECKS.md](CHECKS.md) for the scope of the latest run.

The programs check finite inequalities and numerical enclosures. The mathematical arguments connecting those computations to all Gaussian partitions and to hardness of approximation are in the manuscript.
