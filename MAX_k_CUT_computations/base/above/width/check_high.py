"""Check the high-order graph computation and the eight interval certificates."""
import json, csv
from fractions import Fraction as Q
from pathlib import Path
from math import comb, factorial
import sys
import high_width as hw
from flint import arb

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

def direct(N,M):
    """Compute m! times the coefficients of the formal exponential
    in the ordinary monomial basis, with no truncation of Hermite orders."""
    H=[[1],[0,1]]
    for l in range(2,N+1):
        L=[0]+H[-1]
        for i,c in enumerate(H[-2]): L[i]-=(l-1)*c
        H.append(L)
    P=[[1]]
    result=[]
    for j in range(1,2*N+1):
        C=[0]*(j+1)
        for l in range(1,min(N,j)+1):
            weight=2*comb(j-1,l-1)*M[l]
            for u,x in enumerate(H[l]):
                for v,y in enumerate(P[j-l]): C[u+v]+=weight*x*y
        P.append(C)
        if j%2==0 and j>=22:
            E=sum(C[2*i]*(factorial(2*i)//(factorial(i)*2**i)) for i in range(j//2+1))
            result.append(Q(E,factorial(j)))
    return result

def verify_recurrence(orders):
    for N in sorted(orders):
        hw.transitions=hw.getdp(N)
        for M in [[1]*(N+1),[j*j+1 for j in range(N+1)]]:
            E=direct(N,M)
            for q in [1,2,9]:
                h=hw.sqrt2/q
                out=hw.dptail(list(map(arb,M)),h,arb(1))
                expect=sum(z*Q(1,q**(i+11)) for i,z in enumerate(E))*Q(q*q,4)
                assert out.is_finite() and out>0 and out.overlaps(hw.a(expect))
    print("Verified the positive recurrence against ordinary monomials")

def validate(target,check):
    rows=sorted([json.loads(f.read_text()) for f in target.glob("range-*.json")],
        key=lambda r:r["params"][0])
    family=list(csv.DictReader(open(target.parent/'family.csv')))
    assert len(rows)==len(family)==8
    nextk=92
    count=0
    orders=set()
    for row,rr in zip(rows,family):
        assert all(Q(str(v))==Q(rr[key]) for key,v in zip(('k0','k1','h','d','b','N','uk','mt'),row['params']))
        k,j,h,d,b,N,uk,mt=row["params"]
        assert k==nextk
        orders.add(N)
        if check:
            fresh=json.loads((check/("range-%d.json"%k)).read_text())
            assert fresh["params"]==row["params"]
            assert len(fresh["certs"])==len(row["certs"])
        for n,r in enumerate(row["certs"]):
            l,u=r['lo'],r['hi']
            assert nextk==l<=u<=j
            nextk=u+1
            count+=1
            if check:
                exact=fresh["certs"][n]
                assert (exact['lo'],exact['hi'])==(l,u)
                for key in ('K','D','product'):
                    assert Q(r[key])<=Q(exact[key])
        assert nextk==j+1
        assert Q(d)**2*(k-1)>Q('.8')**2
        K=min(Q(c["K"]) for c in row["certs"])
        D=min(Q(c["D"]) for c in row["certs"])
        assert K>=Q(rr["K"]) and D>=Q(rr["D"])
        assert Q(h)*K>=Q(".30") and D>=Q(".125")
        print(k,j,h,d,b,float(K),float(Q(h)*K),float(D))
    assert nextk==1000001
    print("Verified the range cover on",count,"blocks")
    verify_recurrence(orders)
    if check:
        print("All stored bounds agree with the fresh directed run")

if __name__=='__main__':
    validate(Path(__file__).resolve().parent/'certificates', Path(sys.argv[1]) if len(sys.argv)>1 else None)
