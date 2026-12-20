# Verification record

The two scripts in the parent directory start from the rational data. Neither script reads any file in this directory.

## Four cells at negative correlations

The negative calculation was run in stages.

- The file negative_inputs.log records the price and Gram table computations. It includes the 5,808 affine rows, the polynomial support runs and both spatial score calculations. The output of an earlier budget test has been omitted from this log.
- The file negative_comparison.log records the current budget and local argument. It covers all fourteen two-coordinate tests, 38,682 leaf inequalities, 192 matrix tests and four scalar subdivisions. The mass penalty in the theorem is included throughout these comparisons.
- The file negative_matrix.csv lists the verified matrix residual margins by segment, character, endpoint and test. Character indices start at zero in the order given in the supplied endpoint manuscript.
- The file negative_tables.sha256 gives hashes of the generated plane, normal and score tables used in the comparison. The same files were obtained in two independent generations. The polynomial support output also contains run times, so it has no fixed hash.

The single command `bash run.sh` reproduces the full calculation in the working directory. The included compiler options and arithmetic checks form part of the proof. Run times and numerical matrix nominations may differ. All nominations must pass the directed residual tests.

## Four balanced cells at positive correlations

The file positive.log records a full independent run of `bash run_positive.sh`. This includes the index-one rank test, 2,777 centroid boxes, the positive plane and normal bounds, four compression tests, 48 matrix tests and 55 scalar rectangles.
