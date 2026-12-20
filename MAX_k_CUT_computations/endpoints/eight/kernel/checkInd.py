"""Verify each gain file for a restricted centroid length ratio."""
from indcheck import *
for file in sorted(Path('.').glob('*.ind')):
    rows=check(file.stem)
    lo=-int(json.load(open(file.with_suffix('.json')))['curve'][5])
    assert rows==[tuple(map(int,r)) for r in csv.reader(open(file.with_suffix('.gain')))]
    for a,b,c in rows:
        assert lo<=a<b<0 and c>=0
        lo=b
