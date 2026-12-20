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
@lru_cache(None)
def vertex(y):return D(a(y))
crit=(arb(3).sqrt(),arb(1),arb(0),-arb(1),-arb(3).sqrt())
cd=[D(x)for x in crit]
@lru_cache(None)
def box(s,t):
    X=a(s).union(a(t))
    v=vertex(s); w=vertex(t)
    g=[[x.union(y) for x,y in zip(u,r)] for u,r in zip(v,w)]
    for y,m in zip(crit,cd):
        if X.overlaps(y):
            for i in range(3):
                for j in range(4):g[i][j]=g[i][j].union(m[i][j])
    return X,g[0],g[1],g[2]
def weight(l,r):
    # Scheduling affects only the order of splitting.
    m=max(l,-r)
    return (r-l)/(64 if m>=5 else 16 if m>=4 else 4 if m>=3 else 1)
def run(n,sg,C):
 st=time.monotonic()
 root=[(F(0),F(5))]+[(F(-8),F(8))]*n
 seq=[(root,0)]
 # Tails trimmed off can change L2 norm by at most 4e-8.
 eps=arb(0,a('5e-8'))
 count=0;records=[0]*8;depth=0
 signs=[sg*(-1)**i for i in range(n)]
 base=[arb(int(sg==-1)),arb(0),arb(0),arb(0)]
 while seq:
    r,h=seq.pop()
    count+=1;depth=max(depth,h)
    if h>100 or (count%200000==0):
        print(count,h,npdisplay(r),records,time.monotonic()-st,flush=True)
        if h>100:raise Exception(r)
    c,pv,pdv,v=box(*r[0])
    roots=[box(*z)for z in r[1:]]
    w=[x-y+eps for x,y in zip(base,v)]
    for t,(_,_,_,val) in zip(signs,roots):
        for j in range(4):w[j]+=t*val[j]
    if (dot(w,w)<a('0.000036')):
        records[0]+=1;continue
    if dot(w,w)<C*(c*w[0]-w[1]):
        records[1]+=1;continue
    if 0 not in 2*v[1]*dot(pv,w)-C*w[0]:
        records[2]+=1;continue
    if any(0 not in 2*dot(pv0,w)+C*(z-c)for z,pv0,_,_ in roots):
        records[3]+=1;continue
    if any(t*(C+2*dot(pv1,w))<2*val[1]*dot(pv0,pv0)for t,(z,pv0,pv1,val)in zip(signs,roots)):
        records[4]+=1;continue
    if n>1:
        if any(0 not in C+2*dot(box(r[k][0],r[k+1][1])[2],w) for k in range(1,n)):
            records[5]+=1;continue
    if n==3:
        x,y,z=[q[0]for q in roots]
        u=w[2]*r2; v=2*w[3]/r6
        if sg*v<0 or 0 not in u+v*(x+y+z) or 0 not in C+2*w[1]-v*(3+x*y+y*z+x*z) or 0 not in -C*c+2*w[0]-u+v*x*y*z:
            records[6]+=1;continue
    k=max(range(n+1),key=lambda j:weight(*r[j]))
    si,t=r[k]; mid=(si+t)/2
    for pair in [(si,mid),(mid,t)]:
        y=r.copy(); y[k]=pair
        for j in range(2,n+1):y[j]=(max(y[j-1][0],y[j][0]),y[j][1])
        for j in range(n-1,0,-1):y[j]=(y[j][0],min(y[j+1][1],y[j][1]))
        if all(a0<b0 for a0,b0 in y[1:]):seq.append((y,h+1))
 print('passed',n,sg,count,depth,records,time.monotonic()-st,flush=True)
def npdisplay(r):return [(float(x),float(y))for x,y in r]
def constants(C):
    def m(x):return dot(p(x),p(x))*phi(x)
    for s in (arb(0),3-r6,arb(3),3+r6):
        assert m(s.sqrt())<a('.67')
    assert m(a('3.5'))<a('.22')
    x=arb(5)
    assert (2*m(x)).sqrt()+a('1.3')*((x**4+4*x**2+8)*phi(x)).sqrt()<a('.13')
    x=arb(6)
    assert (a(4)/3*((x**5+5*x**3+15*x)*phi(x)+15*P(x)[0])).sqrt()<a('.009')
    assert (2*P(arb(8))[0]).sqrt()<a('5e-8')
    assert (C-a('1.34')-a('.009')*C.sqrt())/37>a('.006')
    assert C>a(2)/3+a('.44')+a('.13')**2
if __name__=='__main__':
 C=a(sys.argv[1] if len(sys.argv)>1 else '1.61')
 constants(C)
 for n in range(4):
    for sg in [1,-1]:run(n,sg,C)
