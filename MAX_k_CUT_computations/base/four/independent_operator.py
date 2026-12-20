"""Cross-check reduced operators using all six oriented edges. Polynomial
coefficient rotations are compared as exact rational signed squares.
Cubic lift matrices come from Gaussian monomial integration."""
from fractions import Fraction as Q
from itertools import combinations,product
from collections import defaultdict
from functools import lru_cache
from math import factorial as fac, prod
from flint import arb,arb_mat,ctx
import certify as test
import operator4 as ref
ctx.prec=224
def ar(x):return arb(x.numerator)/x.denominator
def close(x,y):
    assert abs(x-y)<arb('1e-41')*(1+abs(x)+abs(y)),(x,y)
V=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
EDGES=list(combinations(range(4),2))
def factorials(m):return prod(fac(i) for i in m)
def inc(m,j):return tuple(x+(i==j)for i,x in enumerate(m))
def dif(x,y):return tuple((i-j)//2 for i,j in zip(x,y))
def add(x,y):return tuple((i+j)//2 for i,j in zip(x,y))
def basis(e,v):
    # Omit 2^(-(a+c)/2), label coordinate from V^T h.
    i,j=EDGES[e];l,h=EDGES[5-e]
    rows=(dif(V[i],V[j]),add(V[i],V[j]),dif(V[l],V[h]))
    P={(0,0,0):1}
    for d,row in zip(v,rows):
        for _ in range(d):
            Qp=defaultdict(int)
            for u,p in P.items():
                for a,b in enumerate(row):
                    if b:Qp[inc(u,a)]+=b*p
            P=Qp
    return {(a,*m):x*t for m,x in P.items()for a,t in enumerate(dif(V[j],V[i])) if x*t}
def flip(i,ch):
    l=next(j for j in range(3)if j!=i)
    return ch[l]
def reduced(ch,i,v):
    P=defaultdict(int)
    for e,s in [(i,1),(5-i,flip(i,ch))]:
        for m,t in basis(e,v).items():P[m]+=s*t
    A=factorials(v)*2**(1+v[0]+v[2])
    return {m:Q(t*abs(t)*factorials(m[1:]),A) for m,t in P.items() if t}
def check_matrix(H,W):
    for (i,j),x in W.items():close(H[i,j],x)
    for i in range(H.nrows()):
        for j in range(H.ncols()):
            if (i,j) not in W:close(H[i,j],0)
def antirows(ch,s):
    r=defaultdict(dict)
    for (i,a,b,c),row in s.items():
        if a+b+c!=1:continue
        j=(a,b,c).index(1)
        if i==j:continue
        q=r[tuple(sorted([i,j]))]
        for k,x in row.items():q[k]=q.get(k,0)+(x if i<j else -x)
    return r
def cross(ch):
    b=ref.basis(ch,13);assert len(b)==len(set(b))==840
    w=defaultdict(dict)
    z=defaultdict(dict)
    for j,(i,*v) in enumerate(b):
        for m,q in reduced(ch,i,v).items():
            w[m][j]=q
            z[m][j]=ar(abs(q)).sqrt()*(1 if q>0 else -1)
    rows=ref.rotations(ch,13)
    for m,row in rows.items():
        assert len({x[0]for x in row})==len(row)
    rr={m:{j:Q(x*abs(x)*num,den) for j,x,num,den in row} for m,row in rows.items()}
    assert rr==w
    cov=defaultdict(int);first={}
    for (i,a,c,d),row in z.items():
        degree=a+c+d
        if degree==0:first[i]=row
        for j,x in row.items():
            for k,y in row.items():
                cov[j,k]+=x*y*((-1)**(degree+1))*3/3**degree
    H,C,C1=test.noise(ch)
    check_matrix(H,cov)
    second=antirows(ch,z)
    normals=set(test.normals(ch))
    assert normals=={j for j,(_,a,c,d) in enumerate(b) if (a,c,d)==(1,0,0)}
    for result,direct in [(C,second),(C1,first)]:
        assert len(direct)<=1
        direct=next(iter(direct.values()),{})
        assert set(direct)==set(result)
        for j,x in direct.items():
            close(x,result[j])
            if j in normals:close(x,0)
        if result:
            pivot=max(result,key=lambda j:float(abs(result[j])))
            assert pivot not in normals and abs(result[pivot])>arb('.5')
    return set(w),set(first),set(second),sum(map(len,w.values()))
def keys(n):
    return [v for v in product(range(n+1),repeat=3) if sum(v)<=n]
def check_operators():
    assert tuple(ref.CHARS)==V
    E=defaultdict(list);Y=set();first=set();second=set();nnz=0
    for ch in V:
        for i,*v in ref.basis(ch,13):E[i,*v].append(flip(i,ch))
        x,y,z,c=cross(ch)
        assert not(Y&x or first&y or second&z)
        Y|=x;first|=y;second|=z;nnz+=c
    assert len(E)==3*560 and all(sorted(v)==[-1,1]for v in E.values())
    assert Y=={(i,*v) for v in keys(13) for i in range(3)}
    assert first==set(range(3)) and second==set(combinations(range(3),2))
    print('All six-edge Cartesian rotations, noise and polar rows agree.',nnz,'nonzero entries.')
@lru_cache(None)
def he(a):
    return {a-2*j:(-1)**j*fac(a)//(2**j*fac(j)*fac(a-2*j)) for j in range(a//2+1)}
def mu(i):return 0 if i%2 else fac(i)//(2**(i//2)*fac(i//2))
@lru_cache(None)
def moment(u,a,b,t):
    return sum(p*q*r*mu(u+i+j+k)for i,p in he(a).items()for j,q in he(b).items()for k,r in he(t).items())
@lru_cache(None)
def linearize(a,b=(0,0,0)):
    r={}
    for t in keys(1+sum(a)+sum(b)):
        m=prod(moment(int(i==0),u,v,l)for i,(u,v,l)in enumerate(zip(a,b,t)))
        if m:r[t]=m/arb(factorials(a)*factorials(b)*factorials(t)).sqrt()
    return r
def lift_physical(data):
    # For each edge, integrate u q against P and P^2 separately.
    out=[]
    for i in range(3):
        H=defaultdict(int)
        for parity in range(2):
            b=[v for v in keys(3)if sum(v)>0 and (v[0]+v[2])%2==parity]
            L=data['L'][2*i+parity]
            G={(v,w):sum(x*y for x,y in zip(u,t)) for u,v in zip(L,b) for t,w in zip(L,b)}
            for (v,w),c in G.items():
                for r,x in linearize(v).items():
                    for s,y in linearize(w).items():
                        H[r,s]+=ar(c)*x*y
                for r,x in linearize(v,w).items():
                    H[(1,0,0),r]-=ar(c)*x/2
                    H[r,(1,0,0)]-=ar(c)*x/2
        for v,w in H:assert (v[0]+v[2]-w[0]-w[2])%2==0
        out.append(H)
    return out
def check_lift(name):
    data=test.rational(name+'.json')
    assert len(data['L'])==6
    H=lift_physical(data)
    R=[[Q(0) for _ in range(6)] for _ in range(6)]
    for ch,charge in zip(V,data['charges']):
        b=ref.basis(ch,13);idx={v:j for j,v in enumerate(b)}
        g={}
        for i,p in enumerate(H):
            for (v,w),x in p.items():
                if (i,*v) in idx:
                    g[idx[i,*v],idx[i,*w]]=x
        A=arb_mat(840,840)
        test.lift(A,ch,data)
        check_matrix(A,g)
        active=[i for i,t in enumerate(ch) if t==1]
        normal=[j for j,(_,a,c,d) in enumerate(b) if (a,c,d)==(1,0,0)]
        assert [b[j][0] for j in normal]==active
        J=[[int(e==i)+flip(i,ch)*int(e==5-i) for e in range(6)]for i in active]
        for e in range(6):
            for f in range(6):
                R[e][f]+=sum(J[i][e]*J[j][f]*charge[i][j]/2 for i in range(len(J)) for j in range(len(J)))
    assert R==test.global_R(data['charges'])
    print(name,'all lift entries and charges agree with monomial integration and six-edge projection.')
if __name__=='__main__':
    check_operators()
    for op in ['T700','T701','T702']:check_lift(op)
