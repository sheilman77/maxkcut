# Endpoint calculations for four labels and sixteen or more

Chapter T uses the four-label certificates, Chapter B uses the three large-label calculations and Chapter R includes the ratio table. `local/hess.py` gives a separate small-radius calculation. The main manuscript does not use it.

Use the environment in the main README. Commands here assume the current directory is `base/` in a disposable copy of the whole project.

    bash verify.sh

To replay only specific results, use any of the following commands.

```sh
bash four/run_all.sh
bash big/run_all.sh
bash above/run_all.sh
bash mid/run_all.sh
python local/hess.py
python ratios/ratios.py
```

The complete verification regenerates tables in the working directories. It can take a substantial amount of time. For the last step of Part VI alone, use the supplied intermediate bounds and run the next command.

```sh
(cd mid && python finish.py)
```

That short test checks the final comparisons for all k = 16 through 50. It assumes the supplied intermediate tables are correct. Use the complete replay to verify their provenance. For 16 labels it uses a common quadratic test in mid/shift. To recompute just the supplemental data at k = 16,17 use bash mid/run_small.sh.

## Structure of the verification

- The directory four contains the moment, support, matrix and scalar verification for the tetrahedron. The independent audit can also be run with bash four/run_audit.sh after the main four-label calculation. See four/AUDIT.md for its scope and limitations.
- The directory big handles the 41 comparisons at k = 51 through 91. The directory above includes the larger finite blocks and the boundary checks for the infinite range. The mass estimates and width estimates use different block decompositions.
- In mid, the directories mid_entry and entry_du handle the initial inequalities from 18 onward. The directories start, shift and extra handle the supplemental inequalities at 16 and 17. The mid_width calculation regenerates the 17 covariance tables in a temporary directory and compares them with the included records. The mid_local and small verifiers handle the localized estimates.
- The logs directory records representative computations. Verification reads its own certificates and recreates the necessary intermediate tables. It does not use diagnostic output in the logs directory. Timings, progress messages and diagnostic floating-point digits may vary.
