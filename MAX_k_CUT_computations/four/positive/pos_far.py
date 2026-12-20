"""Balanced four-cell comparison via a certified centroid deficit."""
from compact_check import *
import affine

DP=Q('.0118')
G=Q('.00975')
MAX=Q('.08')
PATH=Path(__file__).resolve().parent

def verify_centered():
    rows,coeffs,binding=load()
    raw=json.loads(DATA.read_text())
    prepare(raw)
    bounds={}
    for k in set(binding.values()):
        _,Z,xi=params(raw['fields'][k])
        A=[[2*u for u in row]for row in Z]
        bounds[k]=affine.support(A,xi)
        assert bounds[k].is_finite()
    for i,k in binding.items():
        _,linear,xi=rows[i]
        rows[i]=-bounds[k],linear,xi
    assert rows[288][1]==[1,1,1,0,0,0]
    rows[288]=(a(DP)/alph-3*alph,rows[288][1],rows[288][2])
    assert a('.009')>a(aa*G) # rank test with ell=1
    w=[1,1,1,2,2,2]
    stream=iter((PATH/'positive_tree.txt').read_text().splitlines())
    leaves=0;minval=arb(1)
    def visit(lo,hi):
        nonlocal leaves,minval
        rec=next(stream).split()
        if rec[0]=='S':
            j=int(rec[1]);assert 0<=j<6 and len(rec)==2
            t=(lo[j]+hi[j])/2
            v=hi.copy();v[j]=t
            u=lo.copy();u[j]=t
            visit(lo,v);visit(u,hi)
            return
        assert rec[0]=='L' and rec[1]=='0' and len(rec)==3+2*int(rec[2])
        d=3*alph**2;linear=[arb(0)for _ in range(6)]
        for i,z in zip(map(int,rec[3::2]),map(Q,rec[4::2])):
            assert 0<=i<len(rows) and rows[i]is not None and z>=0
            const,A,E=rows[i]
            d+=a(z)*const
            for j in range(6):linear[j]+=a(z)*A[j]
        for j in range(6):
            def f(x):return a(x)*linear[j]-a(w[j]*x*x)
            d+=f(lo[j]).min(f(hi[j]))
        assert d>a(G),(leaves,d)
        minval=minval.min(d)
        leaves+=1
    O=(H-L)/2
    visit([L]*3+[Q(0),Q(0),-O],[Q('.4')]*3+[O,O,O])
    assert next(stream,None)is None
    print('Centroid leaves',leaves,'least margin',minval.str(12),flush=True)

def verify_stability():
    s=a('.65');z=arb(2).sqrt()*a('-1/2').erfinv()
    I=acb.integral(lambda u,analytic:(-acb(z*z)/(1+u.sin())).exp(),0,s.asin())
    assert I.is_finite() and I.imag.contains(0)
    U=2*I.real/pi
    b=energy(2)-(U-s*(energy(1)-a(G)))/s**2
    r=a(MAX)
    assert b+2*r*energy(3)+3*r**2*energy(4)<0
    gap=a(G)+r*(b+r*(energy(3)+r*energy(4)))
    assert gap>a('.000017')
    print('Positive far gap',gap.str(12),flush=True)

if __name__=='__main__':
    verify_centered()
    verify_stability()
