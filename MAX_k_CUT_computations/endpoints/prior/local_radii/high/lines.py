"""Interval proof of the first four Hermite moments inequality. Requires python-flint."""
if not __debug__: raise RuntimeError("Enable assertion checks.")
from flint import arb,ctx
from fractions import Fraction as F
from functools import lru_cache
import sys, time
ctx.prec=128
def a(v):
 if isinstance(v,arb):return v
 v=F(v);return arb(v.numerator)/v.denominator
p0=1/(2*arb.pi()).sqrt()
r2=arb(2).sqrt()
r6=arb(6).sqrt()
def phi(x):return p0*(-x*x/2).exp()
def p(x):return (arb(1),x,(x*x-1)/r2,x*(x*x-3)/r6)
def dp(x):return (arb(0),arb(1),x*r2,(3*x*x-3)/r6)
def P(x):
 v=phi(x)
 return ((x/r2).erfc()/2,v,x*v/r2,(x*x-1)*v/r6)
def dot(v,w):return sum(i*j for i,j in zip(v,w))
def D(x):return p(x),dp(x),P(x)
@lru_cache(65536)
def vertex(y):return D(a(y))
crit=(arb(3).sqrt(),arb(1),arb(0),-arb(1),-arb(3).sqrt())
cd=[D(x)for x in crit]
@lru_cache(65536)
def box(s,t):
    X=a(s).union(a(t))
    v=vertex(s); w=vertex(t)
    g=[[x.union(y) for x,y in zip(u,r)] for u,r in zip(v,w)]
    for y,m in zip(crit,cd):
        if X.overlaps(y):
            for i in range(3):
                for j in range(4):g[i][j]=g[i][j].union(m[i][j])
    return X,g[0],g[1],g[2]
from flint import arb_poly as poly
import json, os
def mat(M,w):return [dot(v,w) for v in M]
def det(A):
 if len(A)==1:return A[0][0]
 return sum(((-1)**j)*x*det([r[:j]+r[j+1:]for r in A[1:]]) for j,x in enumerate(A[0]))
def init(name):
 global den,adj,pol,ld,cmax
 q=json.load(open(name))
 base=poly([-a(q['shift']),arb(1)])
 ld=q['line']
 cmax=F(q['cmax'])
 b=poly(list(map(a,ld)))
 pol=[[sum(a(w[i][j])*base**h for h,w in enumerate(q['Q'])) for j in range(4)] for i in range(4)]
 adj=[[b*(-1)**(i+j)*det([r[:i]+r[i+1:] for m,r in enumerate(pol) if m!=j]) for j in range(4)]for i in range(4)]
 den=det(pol)
 for f in (coeff,B):f.cache_clear()
@lru_cache(None)
def coeff(mid):
 x=poly([a(mid),arb(1)])
 return den(x),[[v(x) for v in r] for r in adj],[[v.derivative()(x)for v in r]for r in pol]
@lru_cache(None)
def B(l,h):
 m=(l+h)/2;t=arb(0,a((h-l)/2))
 q,g,h1=coeff(m)
 d=q(t)
 if not d>0 or d.rad()*6>d.mid():
    assert h-l>F(1,10**8)
    def hull(u,v):return [[s.union(t)for s,t in zip(a,b)]for a,b in zip(u,v)]
    return tuple(hull(u,v)for u,v in zip(B(l,m),B(m,h)))
 return [[v(t)/d for v in r]for r in g],[[v(t) for v in r]for r in h1]
def weight(l,r):
 m=max(l,-r)
 return (r-l)/(64 if m>=5 else 16 if m>=4 else 3 if m>=3 else 1)
def hull(l,h):return a(l).union(a(h))
def local():
 # M positive and inverse norm at most 50, ordered single-interval estimate.
 minors=[det([r[:i]for r in pol[:i]])for i in range(1,5)]
 d0=F(1,1024)
 seq=[(F(0),cmax)]
 leaves=0
 while seq:
    l,h=seq.pop();m=(l+h)/2
    if h-l>F(1,64):
        seq.extend([(l,m),(m,h)]);continue
    T=poly([a(m),arb(1)]);R=arb(0,a((h-l)/2))
    U,_=B(l,h);t=hull(l-d0,h+d0)
    if all(x(T)(R)>0 for x in minors) and all(sum(map(abs,r))<50 for r in U) and 2*phi(t)*dot(p(t),mat(U,p(t)))<a('.998')*a('.737')*(a('1.305')-a('.0993')*t-t*t/30):
        leaves+=1;continue
    assert h-l>F(1,1000000),(l,h,float(m),U)
    seq.extend([(l,m),(m,h)])
 print('local ok',leaves,flush=True)
