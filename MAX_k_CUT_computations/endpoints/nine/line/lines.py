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
 pol=[[sum(a(w[i][j])*base**h for h,w in enumerate(q['Q']))*b for j in range(4)] for i in range(4)]
 adj=[[(-1)**(i+j)*det([r[:i]+r[i+1:] for m,r in enumerate(pol) if m!=j]) for j in range(4)]for i in range(4)]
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
 d0=F(1,256)
 seq=[(F(0),cmax)]
 leaves=0
 while seq:
    l,h=seq.pop();m=(l+h)/2
    if h-l>F(1,32):
        seq.extend([(l,m),(m,h)]);continue
    T=poly([a(m),arb(1)]);R=arb(0,a((h-l)/2))
    U,_=B(l,h);t=hull(l-d0,h+d0)
    if all(x(T)(R)>0 for x in minors) and all(sum(map(abs,r))<50 for r in U) and 2*phi(t)*dot(p(t),mat(U,p(t)))<a('.998'):
        leaves+=1;continue
    assert h-l>F(1,1000000),(l,h,float(m),U)
    seq.extend([(l,m),(m,h)])
 print('local ok',leaves,flush=True)
def run(n,sg):

 st=time.monotonic(); C=arb(1)
 root=[(F(0),cmax)]+[(F(-9),F(9))]*n
 seq=[(root,0)]
 # Bessel bounds tail change in unweighted moment norm by 2e-16.
 eps=arb(0,a('2e-16'))
 count=0;records=[0]*8;depth=0
 signs=[sg*(-1)**i for i in range(n)]
 base=[arb(int(sg==-1)),arb(0),arb(0),arb(0)]
 while seq:
    r,h=seq.pop()
    count+=1;depth=max(depth,h)
    if h>150:
        print(count,h,r,records,time.monotonic()-st,flush=True)
        if h>150:raise Exception(r)
    c,pv,pdv,v=box(*r[0])
    roots=[box(*z)for z in r[1:]]
    if n==1 and sg==1 and abs(c-roots[0][0])<a(1)/256:continue
    w=[x-y+eps for x,y in zip(base,v)]
    for t,(_,_,_,val) in zip(signs,roots):
        for j in range(4):w[j]+=t*val[j]
    ww=w
    M,Md=B(*r[0]);w=mat(M,w)
    if False:
        records[0]+=1;continue
    if dot(w,ww)<C*(c*ww[0]-ww[1]):
        records[1]+=1;continue
    if r[0][0]!=0 and r[0][1]!=cmax and 0 not in 2*v[1]*dot(pv,w)-C*ww[0]-dot(w,mat(Md,w)):
        records[2]+=1;continue
    if any(0 not in 2*dot(pv0,w)+C*(z-c)for z,pv0,_,_ in roots):
        records[3]+=1;continue
    if any(t*(C+2*dot(pv1,w))<2*val[1]*dot(mat(M,pv0),pv0)for t,(z,pv0,pv1,val)in zip(signs,roots)):
        records[4]+=1;continue
    if n>1:
        if any(0 not in C+2*dot(box(r[k][0],r[k+1][1])[2],w) for k in range(1,n)):
            records[5]+=1;continue
    if n==3:
        x,y,z=[q[0]for q in roots]
        u=w[2]*r2; v=2*w[3]/r6
        if sg*v<0 or 0 not in u+v*(x+y+z) or 0 not in C+2*w[1]-v*(3+x*y+y*z+x*z) or 0 not in -C*c+2*w[0]-u+v*x*y*z:
            records[6]+=1;continue
    k=max(range(n+1),key=lambda j:weight(*r[j])if j else (r[0][1]-r[0][0])*2)
    si,t=r[k]; mid=(si+t)/2
    for pair in [(si,mid),(mid,t)]:
        y=r.copy(); y[k]=pair
        for j in range(2,n+1):y[j]=(max(y[j-1][0],y[j][0]),y[j][1])
        for j in range(n-1,0,-1):y[j]=(y[j][0],min(y[j+1][1],y[j][1]))
        if all(a0<b0 for a0,b0 in y[1:]):seq.append((y,h+1))
 print('passed',n,sg,count,depth,records,time.monotonic()-st,flush=True)
if __name__=='__main__':
 if not __debug__:raise RuntimeError()
 init('line.json')
 assert all(2*x<a('2e-16') for x in P(a(9)))
 local()
 for n in range(4):
    for sg in (-1,1):run(n,sg)
