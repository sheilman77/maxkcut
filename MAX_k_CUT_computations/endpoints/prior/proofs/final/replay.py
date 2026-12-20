"""Run from the directory of middle_width.py with python-flint available."""
import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if __name__ == "__main__":
    work = Path(__file__).resolve().parent
    with (work / "family.csv").open(newline="") as source:
        names = [row["row"] + ".json" for row in csv.DictReader(source)]
    if not names or len(names) != len(set(names)):
        raise ValueError("Invalid row names")
    with TemporaryDirectory() as dest:
        subprocess.run([sys.executable, "middle_width.py", dest], cwd=work, check=True)
        for name in names:
            got = json.loads((Path(dest) / name).read_text())
            expected = json.loads((work / "tables" / name).read_text())
            expected["coeffs"]={k:v for k,v in expected["coeffs"].items() if 12<=int(k)<=15}
            if got != expected:
                raise ValueError("Record mismatch for " + name)
    print("Verified", len(names), "assignment width records")
