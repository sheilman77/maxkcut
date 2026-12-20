"""Reproduce coefficient comparisons for the precision audit."""
from fractions import Fraction as Q
from pathlib import Path
import json
if not __debug__: raise RuntimeError("Enable assertions")
files=sorted(Path('computed').glob('*/*.json'))
assert len(files)==3
count=0
for filename in files:
    original=filename.relative_to('computed')
    one=json.loads(original.read_text())
    support=Path(__file__).resolve().parents[2]/"negative/k16plus/tables/big/width"/original
    assert json.loads(support.read_text())==one
    assert json.loads(filename.read_text()) == one
    two=json.loads((Path('higher')/original).read_text())
    assert set(one["coeffs"])==set(two["coeffs"])==set(map(str,range(51,92)))
    assert all(len(r)==5 for r in one["coeffs"].values())
    h,d=one['parameters'][:2]
    fine=Path(f'fine-{h}-{d}.json')
    mincoeff={}
    print(original)
    for k,row in one['coeffs'].items():
        for name,v in row.items():
            slope=Q(two['coeffs'][k][name])-Q(v)
            assert slope>=-Q(1,10**10)
            if slope<0:print('Lower by',-slope,'in the same-grid precision test',k,name)
    assert fine.is_file()
    more=json.loads(fine.read_text())
    for k,row in one['coeffs'].items():
        for name,v in row.items():
            count+=1
            delta=Q(more[k][name])-Q(v)
            mincoeff[name]=min(mincoeff.get(name,delta),delta)
    print('Finer-grid gain by coefficient',mincoeff)
    assert min(mincoeff.values())>0
assert count==615
print("Strict improvements checked for all",count,"stored numbers")
