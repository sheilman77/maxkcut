"""Extra rational checks on the upper bounds from the entry certificates."""
from pathlib import Path
import sys
import csv
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Do not turn off assertions")

if len(sys.argv) != 2:
    raise SystemExit(f"Usage: {Path(sys.argv[0]).name} ROOT  (directory containing big, above and mid)")
root = Path(sys.argv[1]).resolve()
for folder,kmin,kmax in [('big',51,91),('above',92,1000)]:
    with (root/folder/'entry'/'slices.csv').open() as inp:
        rows=list(csv.DictReader(inp))
    assert [int(s['k']) for s in rows]==list(range(kmin,kmax+1))
    for s in rows:
        k=int(s['k'])
        n=k-1
        u=Q(n*n,k*(n-1))*(Q(s['m2'])+Q(1,10**12)-1)
        assert 0<u<10
        assert Q(s['L'])>=6*u
        assert Q(s['C'])+Q(s['tail'])>=Q(1,2000)
        assert 0<=Q(s['A3'])+Q(1,10**12)<Q(172,1000)
    print(f'Slices {kmin} to {kmax} passed')
