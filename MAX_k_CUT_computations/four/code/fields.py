"""Rebuild chaos coordinates directly from the independent winner moments."""
import time, json, math
from pathlib import Path
from itertools import permutations, product
from collections import defaultdict
from flint import fmpz_mpoly_ctx
from moments import *

verts=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
def multi(n):
    for i in range(n+1):
        for j in range(n-i+1):
            yield (i,j,n-i-j)
@lru_cache(None)
def basis(d):
    gen=fmpz_mpoly_ctx.get(['x','y','z']).gens()
    z=[sum(i*j for i,j in zip(v,gen)) for v in verts]
    pw=[[p**j for j in range(d+1)] for p in z]
    h=defaultdict(lambda:arb(0))
    for i in range(d+1):
        for j,k,l in multi(d-i):
            C=moment(i,j,k,l)/(2**d*fact(i)*fact(j)*fact(k)*fact(l))
            for t,m in (pw[0][i]*pw[1][j]*pw[2][k]*pw[3][l]).to_dict().items():
                h[tuple(map(int,t))]+=C*int(m)
    out={}
    for t in multi(d):
        vec=[h[t]*sum(v[j]*math.prod(s**a for s,a in zip(v,t)) for v in verts)/2 for j in range(3)]
        if any(x!=0 for x in vec):out[t]=vec
    assert (sum(x*x*math.prod(map(fact,t)) for t,r in out.items() for x in r)-energy(d)).contains(0)
    return out
def parameters(v):
    C={int(j):[[Q(z) for z in row] for row in cm] for j,cm in v['coefficients'].items() if any(Q(x) for row in cm for x in row)}
    Z=[[Q(z) for z in row] for row in v['calibration']]
    xi=list(map(Q,v.get('xi',[0]*3)))
    return C,Z,xi
def combine(C,Z,xi):
    ps={(0,0,0):list(map(a,xi))}
    for t in multi(1):ps[t]=[2*a(row[t.index(1)]) for row in Z]
    en=0
    for d,B in C.items():
        assert d>=2 and d!=3
        en+=4*energy(d)*sum(a(B[i][i]) for i in range(3))/3
        for t,x in basis(d).items():
            ps[t]=[-4*sum(a(r)*s for r,s in zip(row,x)) for row in B]
    eq=2*alph*sum(a(Z[i][i]) for i in range(3))-en
    norm2=sum(x*x*math.prod(map(fact,t)) for t,r in ps.items() for x in r)
    tail=norm2.sqrt()*(3*(arb(11)/arb(2).sqrt()).erfc()).sqrt()
    assert tail<arb('1e-10')
    return ps,eq,en
def orbitkey(v):
    C,Z,xi=parameters(v)
    c=[Z]+[C[d] for d in sorted(C)]
    def transform(p,s):
        return tuple([xi[p[i]]*s[i] for i in range(3)]+[M[p[i]][p[j]]*s[i]*s[j] for M in c for i in range(3) for j in range(3)])
    return tuple(sorted(C)),min(transform(p,s) for p in permutations(range(3)) for s in verts)
