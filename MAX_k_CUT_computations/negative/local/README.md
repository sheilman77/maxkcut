# Uniform negative local estimates

The estimates correspond to Chapter NL.

The proof uses the local and intermediate estimates in the accompanying endpoint package. The directory passed to the verifier must contain the prior/local_radii directory. The endpoint results, including the line inequality and the cubic certificates, are premises of this extension.

## Replay

Use the Python, NumPy, SciPy, python-flint and C++ environment of the endpoint package, on a little-endian machine with IEEE 754 binary64, rounding to nearest and assertions enabled. Run

```bash
bash verify.sh ../../endpoints
```

The script builds in a fresh temporary directory. It reads the endpoint source files, generates the derivative and angular tables, runs the low-degree tests and integrates every new angular test from scratch. Only one CPU core is needed. The output in verified.log provides a comparison. The solvers only propose bounds. Differences in the proposed decimal parameters are harmless when all interval and rational checks pass.

- cert/unif.py rescales the derivative table on each strip and checks the high-degree and low-degree estimates.
- cert/grid.py enumerates the 66 closed strips.
- angular/bridge.cpp implements the grouped angular integration.
- angular/params.py specifies the fixed fields.
- angular/support.py checks exterior and initial estimates.
- angular/proof.py constructs the two types of derivative arrays and checks the angular bounds by rational inequalities.

The signed program arguments -8 and -9 select the endpoint tests with a lower score. The positive arguments 5 through 9 select the inequalities needed for interpolation. The last line of a successful replay reads "Uniform local and intermediate tests passed."
