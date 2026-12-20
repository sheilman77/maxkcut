"""Run the regression tests and compare the three computed tables to the CSVs."""

import argparse
import csv
import math
import os
from pathlib import Path
import unittest

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import agreement
import facets
import transfer

HERE = Path(__file__).resolve().parent
TABLES = (agreement, facets, transfer)


def compare(name, records):
    with (HERE / "expected" / f"{name}.csv").open(newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != list(records[0]):
            raise ValueError(f"{name}: columns differ")
        expected = list(reader)
    if len(records) != len(expected):
        raise ValueError(f"{name}: row count changed")
    for i, (row, ref) in enumerate(zip(records, expected), 1):
        for key, x in row.items():
            # No absolute tolerance on probabilities, masses and gaps, even
            # for values many orders of magnitude smaller than 1e-15.
            if key in {"k", "order", "R"} or ref[key] == "" or x == "":
                ok = str(x) == ref[key]
            else:
                atol = {"relative_change": 1e-9, "rotation_residual": 1e-12,
                        "offset_residual": 1e-12, "log10_quadratic": 1e-8}.get(key, 0)
                rtol = 0 if key == "log10_quadratic" else 1e-8
                ok = math.isfinite(x) and math.isclose(x, float(ref[key]),
                                                       rel_tol=rtol, abs_tol=atol)
            if not ok:
                raise ValueError(f"{name} row {i}, {key}: got {x}, expected {ref[key]}")
    print(f"Passed {name} ({len(records)} rows).", flush=True)


def save_table(path, records):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def crosscheck():
    """Numerical comparison to the independently enclosed MAX-k-CUT probabilities."""
    filename = HERE.parent / "MAX_k_CUT_computations" / "ratios.csv"
    if not filename.exists():
        print("No companion MAX-k-CUT table found. Skipping the cross-check.")
        return
    with filename.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if [int(row["k"]) for row in rows] != list(range(4, 52)):
        raise ValueError("incomplete companion ratio table")
    residuals = []
    for row in rows:
        k = int(row["k"])
        estimate = 1.0 - agreement.agreement(k, -1.0/(k-1))
        residuals.append(abs(estimate - float(row["lower"])))
    err = max(residuals)
    if not all(math.isfinite(x) for x in residuals) or err > 1e-10:
        raise ValueError("agreement quadrature disagrees with the MAX-k-CUT table")
    print(f"48 cut ratios cross-checked. Largest deviation from lower endpoint {err:.3g}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="optional directory for recomputed CSV files")
    args = parser.parse_args()
    if args.output:
        if args.output.resolve() == (HERE / "expected").resolve():
            parser.error("choose a directory other than the reference directory")
        args.output.mkdir(parents=True, exist_ok=True)
    suite = unittest.defaultTestLoader.discover(str(HERE/"tests"))
    if not suite.countTestCases() or not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
        raise SystemExit(1)
    for module in TABLES:
        data = module.rows()
        if args.output:
            save_table(args.output / f"{module.__name__}.csv", data)
        compare(module.__name__, data)
    crosscheck()
    print("All numerical diagnostics passed.")


if __name__ == "__main__":
    main()
