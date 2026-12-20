# Gaussian simplex comparison at the MAX-k-CUT endpoint, five through nine labels

Sections 2.5–2.9 treat the five cut endpoints. See the table under “Where the estimates meet” in the guide to the proofs for the alignment and definitions. The subdirectory `prior` holds the common estimates and the proof for ten through fifteen labels.

## Which calculation proves what

If agreement is at most the regular partition's agreement, the following are the bounds used for the final comparison.

| k | Global or localized consequence | Range proved by transfer estimates | Main verification |
|---|---|---|---|
| 5 | D < .01654 | D ≤ .01654 | 153 strips after the .001300 estimate |
| 6 | D ≤ .01243720024 | D ≤ .01270 | 587 strips after the .000975 estimate |
| 7 | N < .1067 | N ≤ .10735 or D ≤ .00704 | 720 strips and a concave lower bound for larger D |
| 8 | D < .000227942 | D ≤ .000397 | 90 global and 157 local boxes |
| 9 | D < .000152375 | D ≤ .000274 | 104 global and 95 local boxes |

The seven-label global exclusion uses 133 boxes with T ≥ .58. The last step is a separate spectral argument. The file **transitions.py** checks its scalar endpoints by rational arithmetic. 

## Reproduction

Use a fresh, writable copy on little-endian x86-64 Linux, Python 3.12, NumPy, SciPy, python-flint, Bash and g++ with C++17 and C++20 support. The Python versions used for the verification are pinned in **../requirements.txt**. Use ordinary IEEE binary64 round-to-nearest. Keep Python and C++ assertions enabled and retain the compilation flags in the scripts. Numerical optimizers propose certificates. Inequalities, including the error allowances on floating-point integrations, are checked separately. Some scripts replace intermediate files and logs.

Run commands from `endpoints/` in a disposable working copy. The top-level driver uses a temporary directory automatically.

    bash quick.sh

The short run checks the saved transfer integrals for five through seven labels, the exact integer quartic certificate at seven, the final six-label linear-programming bounds, and the final seven-, eight- and nine-label subdivisions. It also checks the last scalar transitions. It assumes the supplied integral tables and previous lemmas. It does not recompute the integral tables or establish that the programs implement the analytic estimates.

For the longer calculations use

    bash recompute.sh

This sequential driver expands to the commands below. The individual stages were run separately during preparation. They can require substantial CPU time, particularly the transfer integrations and the grouped width estimates. Run the upstream calculations as described in `prior/README.md` and `../base/README.md` before regenerating the complete chain.

    (cd prior/proofs/ratios && python3 ratios.py > regenerated.csv && cmp ratios.csv regenerated.csv)
    bash prior/disagreement/run.sh
    bash prior/five/run.sh
    bash prior/local_radii/check.sh
    bash prior/local_radii/addendum/verify.sh
    bash prior/local_radii/bridge5/check.sh
    (cd prior/local_radii/cubic678 && python3 cubic678.py)
    bash prior/local_radii/bridge6/check.sh
    bash prior/local_radii/bridge7/check.sh
    bash nine/replay.sh
    bash eight/replay.sh
    (cd six && bash run.sh)
    bash seven/replay.sh
    python3 transitions.py

## Review map

- **Chapter F5** uses the cap bound in **prior/five** and the local theorem and addendum in **prior/local_radii**. The intermediate transfer tests are in **prior/local_radii/bridge5**.
- **Chapter F67** uses the same transfer argument with the modifications in **bridge6**, **bridge7** and **cubic678** under **prior/local_radii**. In **bridge7/quartic.py** the characteristic polynomial of the negative 105 by 105 matrix is checked over the integers. The final interval checks use **proof.py verify** in the respective folders.
- **six/** contains the global estimate at six labels. It uses the common score and length-dependent scores, then bounds the polar loss by a dual calculation on the length panels. The verified maximum is 1243720024 in units of 10⁻¹¹. The pessimistic agreement bound used in this calculation is 1 − .89153415.
- **seven/kernel** verifies the conditional moment profiles. **seven/entry** verifies both the unconditional and conditional entry estimates. **seven/final** contains the changes to the tilt, the projection and mixed estimates, and the final comparison. The simultaneous radial and common quadratic tests use the bound λ ≤ .65 and pay the mixed cost in **fb7.py**. No such common test is required at eight or nine labels.
- **Chapter F8**, Section 3.1, proves the quantitative estimate for tilted rectangles. **Chapter F9** develops the joint axial and radial comparison, the grouped graph bounds and the transfer calculation. The directories **eight** and **nine** have replay scripts and component logs. The eight-label calculation uses the shared line and joint calculations in **nine**.
- The ratio enclosures are in **prior/proofs/ratios/ratios.csv**. The five rows are also copied to **thresholds_5_to_9.csv**. The last two columns of the original file give numerical integration parameters.
