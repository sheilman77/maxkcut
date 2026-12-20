# Verification history

## GitHub package, December 19, 2026

The summary run passed on x86-64 Linux with CPython 3.12, NumPy 2.3.5, SciPy 1.17.0 and python-flint 0.9.0. See [the saved output](verification/summary-2026-12-19.log). Syntax checks covered 381 Python files, 52 shell scripts and 22 C++ sources. The extensions, full regeneration and separate four-label audit were outside this run.

The summary was run on the original computation package. Every Python, C++ and shell source and every numerical input matches that package byte for byte. The three table excerpts in Guide.tex and base/notes/Exact_Thresholds.tex were refreshed from the AMS source and the table checker was run again. The references in the results table now use section numbers. Only machine-specific paths were removed from two historical logs. The file manifest was regenerated.

AMS manuscript source SHA-256

    c6d0852171d411cca9cfefbdaacd872228943362907638641c69b4932cd0e18c

### Interpreting two historical failures

- The earlier log [width_lower.log](endpoints/prior/proofs/logs/width_lower.log) records a failed attempt. The subsequent [width_retry.log](endpoints/prior/proofs/logs/width_retry.log) reports verification of all three assignment width records.
- In [audit-higher.log](verification/width/audit-higher.log), increasing arithmetic precision on a fixed grid gave slightly weaker bounds for three coefficients. Doubling the integration panels improved all 615 stored bounds. See [the comparison](verification/width/comparison.log) and [the historical account](VERIFICATION.md).

## Original December 18 archive

The numerical programs and saved inputs were taken from the consolidated proof package. The computational sources, stored data and original logs were compared byte for byte with that package. The two table inputs for base/tables.py were extracted from the 311-page manuscript. Their filenames are retained for the checker.

Reference LaTeX source SHA-256

    fa49f3f7d2b77a3fea95287f68f73abffbdcd68e04db12dc9431cb39d9104831

### Checks repeated on December 18, 2026

- Syntax checks for 381 Python files, 52 shell scripts and 22 C++ sources.
- The summary driver recalculated both ratio tables, tested the width data and replayed the final comparisons from saved inputs. See verification/current/summary.log.
- The four-label scalar calculation in Chapter T, Section 8, was also run with python-flint 0.9.0 and the C++ score-grid program. It accepted 103 rectangles at radius 0.0097, with minimum bound 0.00104627124308, above 0.0001. The independent scalar calculation accepted 144 triangles at the same radius. See verification/current/four_scalar.log.
- The Chapter T plane and normal Gram tables were regenerated with plane_verify.py and tgram.py. The three JSON files cited in the manuscript, the three additional plane profiles and the logs plane.log and tgram.log are included in verification/current/. The main drivers regenerate these tables in their own working directories.

The environment used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, python-flint 0.9.0 and GNU g++ 14.2.0. The score-grid input and output for the four-label calculation are included in verification/current/. In a disposable copy, the following reproduces the scalar calculation from the package root after activating the Python environment.

    cd base/four
    bash build.sh
    python3 scoredata.py 64
    ./scoregrid < score-grid-64.in > score-64.out
    cmp score-grid-64.in ../../verification/current/score-grid-64.in
    cmp score-64.out ../../verification/current/score-64.out
    python3 reduce.py .0097
    python3 independent_scalar.py

The scalar calculation assumes the operator bounds. The full matrix verification, the extensions mode and the complete upstream regeneration were outside this replay. See VERIFICATION.md for earlier runs and their limitations.
