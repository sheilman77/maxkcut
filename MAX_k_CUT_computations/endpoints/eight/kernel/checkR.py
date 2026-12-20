"""Reproduce the joint axial and radial conditional-moment profiles."""
from verifyR import *
if __name__=='__main__':
    assert len(sys.argv)==2, "Supply the path to the endpoint ratios.csv"
    ratios={int(r['k']):r['lower'] for r in csv.DictReader(open(sys.argv[1]))}
    for file in sorted(Path('.').glob('*.json')):
        pf=json.load(open(file))
        k=pf['k']
        assert pf['ratio']==ratios[k]
        if file.stem in ('g80','j819'): assert all(R(z[3]) <= R(".65") for z in pf["witness"].values())
        vals=profile(k,pf)
        vals.extend([pf['tau'],pf['shift'],pf['curve'][5]])
        table=list(csv.reader(open(file.with_suffix('.csv'))))
        assert table[0]==['k','A','B','C','U','E','tau','shift','u']
        assert table[1:]==[[str(v) for v in vals]]
        print(file, 'verified',flush=True)
