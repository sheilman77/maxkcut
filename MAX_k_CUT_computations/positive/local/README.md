# Balanced positive local estimates

Chapter PL uses the notation and estimates of Chapter NL from the negative interval and the local and intermediate arguments of the accompanying endpoint package.

## Replay

Use the Python, NumPy, SciPy, python-flint and C++ environment specified by the endpoint package. Use a little-endian machine with IEEE 754 binary64, rounding to nearest and assertions enabled. Run

```bash
bash verify.sh ../../endpoints
```

The directory passed as argument must contain prior/local_radii. The script reads its source files and rebuilds the tables in a temporary directory. The local paper's four-moment inequality and the angular interpolation rules are premises. The script verifies every new numerical step and includes the following parts.

- high/high.py bounds the quadratic level and the smoothing cost.
- high/arrays.py constructs the lower derivative tables for the positive interval.
- cert/poslow.py verifies the small-loss comparison.
- angular/check.py verifies the fourth-moment inequalities by exact integer products.
- angular/bridge.cpp integrates the grouped angular tests in angular/params.py.
- angular/support.py and angular/proof.py check the initial estimates, exterior and rational coverage of every strip.

The script needs only one CPU core. A successful replay ends with "Balanced positive local tests passed." The optimizer proposals may vary between platforms. Every proposal must pass the supporting exact or interval inequalities.
