"""Verify the committed files and rerun the standard-library comparisons."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CUT = ROOT / "MAX_k_CUT_computations"


def verify_manifest(directory):
    count = 0
    for line in (directory / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        file = directory / name
        if not file.is_file() or hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Missing or changed file: {file.relative_to(ROOT)}")
        count += 1
    if not count:
        raise SystemExit("Empty manifest")
    print(f"{count} files checked against {directory.name}/SHA256SUMS.", flush=True)


def run(script):
    subprocess.run([sys.executable, "-B", script.name], cwd=script.parent, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--notes", action="store_true",
                        help="also run the NumPy and SciPy diagnostics")
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE") not in (None, "", "0"):
        raise SystemExit("Enable Python assertions before running the checks.")
    verify_manifest(ROOT)
    verify_manifest(CUT)
    # base/tables.py and endpoints/transitions.py use paths relative to the root.
    for name in ("base/tables.py", "endpoints/transitions.py"):
        subprocess.run([sys.executable, "-B", name], cwd=CUT, check=True)
    run(CUT / "verification/width/comparison.py")
    print("Saved-data checks passed.", flush=True)
    if args.notes:
        run(ROOT / "negative-simplex/reproduce.py")


if __name__ == "__main__":
    main()
