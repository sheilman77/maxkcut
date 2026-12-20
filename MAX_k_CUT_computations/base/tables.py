"""Verify the two published tables against the rational decimal endpoints."""
from fractions import Fraction
from pathlib import Path
import csv
import re

root = Path(__file__).resolve().parents[1]
if not __debug__:
    raise RuntimeError("Enable assertions")
def read(path, ks, places):
    with (root/path).open() as f:
        data = list(csv.DictReader(f))
    assert [int(r['k']) for r in data] == list(ks)
    for r in data:
        a, b = Fraction(r['lower']), Fraction(r['upper'])
        assert 0 < a < b < 1 and b-a == Fraction(1,10**places)
    return {int(r['k']): r for r in data}

for path in ["base/ratios/ratios.csv", "endpoints/prior/proofs/ratios/ratios.csv"]:
    assert (root/'ratios.csv').read_bytes() == (root/path).read_bytes()
all_rows = read("ratios.csv", range(4,52), 15)
short = read("endpoints/thresholds_5_to_9.csv", range(5,10), 15)
for k, row in short.items():
    for col in ("lower", "upper"):
        assert row[col] == all_rows[k][col]
fine = read("verification/ratios28.csv",range(5,10),28)
main = (root/'base/notes/Exact_Thresholds.tex').read_text()
entries = re.findall(r'\b(\d+)\s*&\s*(0\.\d{15})\b', main)
assert sorted((int(k),s) for k,s in entries) == [(k,r['lower']) for k,r in all_rows.items()]
guide = (root/'Guide.tex').read_text()
for k,r in fine.items():
    a,b = all_rows[k],r
    assert Fraction(a['lower']) <= Fraction(b['lower']) < Fraction(b['upper']) <= Fraction(a['upper'])
    assert re.search(r'\b'+str(k)+r'\s*&\s*'+re.escape(b['lower'])+r'\b',guide)
bounds = {5:(".01654",".01654"),6:(".01243720024",".01270"),
          7:(".1067",".10735"),8:(".000227942",".000397"),9:(".000152375",".000274")}
for k,(a,b) in bounds.items():
    metric="N" if k==7 else "D"
    op=r"\le " if k==6 else "<"
    assert Fraction(a)<=Fraction(b)
    assert f"{k}&$-1/{k-1}$&${metric}{op}{a}$&${metric}\\le {b}$" in guide
print("Checked 48 cut ratios, five finer enclosures and the printed lower endpoints.")
