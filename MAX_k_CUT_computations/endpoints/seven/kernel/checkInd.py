"""Verify each individualized axial gain, including its mass cost."""
from pricecheck import *
for file in sorted(Path('.').glob('*.ind')):
    rows=check(file.stem)
    bound=int(json.load(open(file.with_suffix('.json')))['curve'][5])
    tab=[tuple(map(int,r)) for r in csv.reader(open(file.with_suffix('.gain')))]
    assert len(tab)==len(rows)
    last=-bound
    for (l,h,c,M,p),(l0,h0,c0,M0,p0) in zip(tab,rows):
        assert -bound<=l<h<=bound and 0<=c<=c0 and M>=0
        assert (l,h,M,p)==(l0,h0,M0,p0) and last<=l
        last=h
    print(file, 'verified', flush=True)
