# Common estimates and the endpoints for ten through fifteen labels

Chapter E uses Part VI of Chapter B. Chapters D, F, L and A provide the Hermite tests and width estimates, five-cell cap bound, local comparison, and five-cell refinement respectively. Run the commands in this directory in a disposable working copy.

## Running the arithmetic

Use a working copy on x86-64 Linux. The checks use Python 3.12, NumPy, python-flint, SciPy, Bash, and g++ with C++17 and C++20 support. The tested versions are in ../../requirements.txt. Use the default IEEE rounding mode. Leave assertions enabled. The provided compilation flags are important.

For the final scalar checks from the bundled tables run the following from the directory containing this README.

    bash proofs/replay.sh summary

This regenerates the final comparisons using stored intermediate bounds. The expected numbers of boxes include intermediate subdivisions.

| k | transition T | global boxes | local boxes | combined boxes |
|---|---|---|---|---|
| 10 | .37 | 110 | 125 | 235 |
| 11 | .345 | 66 | 63 | 129 |
| 12 | .35 | 92 | 49 | 141 |
| 13 | .35 | | | 71 |
| 14 | .40 | | | 19 |
| 15 | .40 | | | 17 |

To regenerate the supporting tables for the main supplement, run the following. This is a substantially longer calculation. The script regenerates tables in place or in temporary directories and checks them against their stored values where appropriate.

    bash proofs/replay.sh

The **proofs/logs** directory contains records from the component runs. Checks were run by stage, including the final summary from the assembled package. The scripts that generate tables terminate on failed proof assertions. Some also print ordinary floating-point diagnostics.

| Directory within proofs | Role |
|---|---|
| ratios | Hermite computation of the algorithm's endpoint value |
| kernel | Conditional moment matrices, one-dimensional enclosures and resulting global coefficients |
| entry, lower/entry | Upper bounds on the centroid lengths, first Hermite deficit and mass errors |
| line | Four-moment comparison and finite Gram checks, including arbitrary extra Gaussian dimensions |
| cross, ten/excess | Simultaneous comparison of transfers and high-order cross terms |
| slopes | Perturbations of the selected score with one slope per label |
| local, lower/local, ten/local | Local constants, including the two profiles for ten labels |
| final, lower/final, ten/final | Width estimates, length interpolation, and the final interval subdivision |

The ten-label check shares the verified width tables and initial estimates in lower. Part VI of the earlier manuscript supplies the underlying width inequalities. The additional width records w8 through w13 and z1 use the refinements in Section 8 of this supplement.

For the companion estimates use the four commands below. The five-cell addendum reuses the local comparison calculations and must follow them.

    bash disagreement/run.sh
    bash five/run.sh
    (cd local_radii && bash check.sh)
    (cd local_radii && bash addendum/verify.sh)
