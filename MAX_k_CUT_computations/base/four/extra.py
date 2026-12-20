"""Mix a calibrated field and affine prices. IDs <288 are old fields; IDs
>=295 refer to affine prices in the existing orientation, offset by 295."""
from fractions import Fraction as Q
import json,math
from itertools import permutations,product
from pathlib import Path
HERE=Path(__file__).resolve().parent
def matrix(x):
    return tuple(tuple(map(Q,row)) for row in x)
def vec(x):return tuple(map(Q,x))
def compose(fd,terms):
    js=[];weights=[]
    for k,y in terms.items():
        j=int(k);a=Q(y);assert a>0
        if 0<=j<288:
            f=fd['fields'][j];Z=matrix(f['calibration']);Xi=vec(f.get('xi',[0]*3));C={int(d):matrix(M) for d,M in f['coefficients'].items()}
        else:
            assert 295<=j<6103
            p=fd['price_rows'][j-295];A=matrix(p['A']);Z=tuple(tuple(x/2 for x in row)for row in A);Xi=vec(p['eta']);C={}
        js.append((a,Z,Xi,C))
    def matadd(items):
        return tuple(tuple(sum(a*M[i][j]for a,M in items) for j in range(3))for i in range(3))
    Z=matadd([(a,z)for a,z,_,_ in js]);Xi=tuple(sum(a*x[i]for a,_,x,_ in js)for i in range(3))
    C={d:matadd([(a,c[d])for a,_,_,c in js if d in c])for d in sorted({d for _,_,_,c in js for d in c})}
    return Z,Xi,C
def images(fd,terms):
    Z,Xi,C=compose(fd,terms)
    seen=set()
    for p in permutations(range(3)):
        for s in product((1,-1),repeat=3):
            if s[0]*s[1]*s[2]!=1:continue
            def tx(M):
                return [[str(s[i]*s[j]*M[p[i]][p[j]])for j in range(3)]for i in range(3)]
            f={'calibration':tx(Z),'xi':[str(s[i]*Xi[p[i]]) for i in range(3)],'coefficients':{str(d):tx(c)for d,c in C.items()}}
            key=str(f)
            if key not in seen:seen.add(key);yield f
def add_fields(fd,terms,bound,index):
    rows=list(images(fd,terms))
    assert len(rows)<=24
    for j,v in enumerate(rows):
        f=fd['fields'][index+j]
        f.clear();f.update(v);f['epsilon_upper']=str(bound)
    return len(rows)
EXTRA=[
(40,'.003439',{17:'.16',15:'.042',16:'.042',248:'.12',251:'.12',5743:'.12',5744:'.12'}),
(64,'.002953',{17:'.54',260:'.2',264:'.11',265:'.11',3967:'.132',3968:'.132'})]
def prepare(fd):
    for j,bound,terms in EXTRA:
        assert add_fields(fd,terms,bound,j)==12
def verify(fd):
    import bound as b
    assert b.ctx.prec >= 400
    prepare(fd)
    for j,bound,terms in EXTRA:
        f=fd['fields'][j]
        ps,eq,en=b.combine(*b.parameters(f))
        assert max(map(sum,ps))==14
        ep,n,E=b.integrate(ps,eq,8)
        print('Additional field',j,'n',n,'established cap',ep.str(18),'requested',bound)
        assert ep<b.a(bound)
if __name__=='__main__':
    import sys
    default=HERE/'coefficients.json'
    path=Path(sys.argv[1]) if len(sys.argv)>1 else default
    verify(json.loads(path.read_text()))
