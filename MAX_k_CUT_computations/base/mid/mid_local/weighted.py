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
def weight(l,r):
    # Scheduling affects only the order of splitting.
    m=max(l,-r)
    return (r-l)/(64 if m>=5 else 16 if m>=4 else 4 if m>=3 else 1)
def run(n,sg,C,h0,station=True):

 st=time.monotonic()
 root=[(h0,F(10) if station else h0)]+[(F(-9),F(9))]*n
 seq=[(root,0)]
 # Bessel bounds tail change in unweighted moment norm by 5e-10.
 eps=arb(0,a('5e-10'))
 count=0;records=[0]*8;depth=0
 signs=[sg*(-1)**i for i in range(n)]
 base=[arb(int(sg==-1)),arb(0),arb(0),arb(0)]
 while seq:
    r,h=seq.pop()
    count+=1;depth=max(depth,h)
    if h>100:
        print(count,h,npdisplay(r),records,time.monotonic()-st,flush=True)
        if h>100:raise Exception(r)
    c,pv,pdv,v=box(*r[0])
    roots=[box(*z)for z in r[1:]]
    if n==1 and sg==1 and abs(c-roots[0][0])<a(".02"):continue
    w=[x-y+eps for x,y in zip(base,v)]
    for t,(_,_,_,val) in zip(signs,roots):
        for j in range(4):w[j]+=t*val[j]
    ww=w
    w=mat(w)
    if dot(w,ww)<a('1e-8'):
        records[0]+=1;continue
    if dot(w,ww)<C*(c*ww[0]-ww[1]):
        records[1]+=1;continue
    if station and 0 not in 2*v[1]*dot(pv,w)-C*ww[0]:
        records[2]+=1;continue
    if any(0 not in 2*dot(pv0,w)+C*(z-c)for z,pv0,_,_ in roots):
        records[3]+=1;continue
    if any(t*(C+2*dot(pv1,w))<2*val[1]*dot(mat(pv0),pv0)for t,(z,pv0,pv1,val)in zip(signs,roots)):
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

from flint import arb_mat
def mat(z):return [dot(v,z) for v in B]
def setB(u):
 global B
 R=arb_mat(4,4)
 for i in range(4):R[i,i]=1
 from itertools import combinations
 for (i,j),z in zip(combinations(range(4),2),u):R[i,j]=R[j,i]=a(z)/10000
 for j in range(1,5):
    assert arb_mat([[R[i,k]-a(int(i==k))/4 for k in range(j)]for i in range(j)]).det()>0
 J=R.inv()
 B=[[J[i,j]for j in range(4)]for i in range(4)]
def constants():
    threshold=a('.75')
    def q(y):
        v=p(y);return dot(v,mat(v))
    def M(y):return dot(p(y),p(y))*phi(y)
    assert 4*(a('.2')+2*M(a(5))+a('.13')**2)<a('1.07')
    assert (2*M(a(5))).sqrt()+a('1.3')*((5**4+4*5**2+8)*phi(a(5))).sqrt()<a('.13')
    assert (2*P(a(9))[0]).sqrt()<a('5e-10')
    assert 2*(2*P(a(8))[0]).sqrt()<a('1e-4')
    assert (2*(a(1)+a(21)**2/2+a(328)**2/6).sqrt())<a(270)
    assert 2*(a(1)+a('11.75')**2/2+a(130)**2/6).sqrt()<a(108)
    x=a(11)
    assert (a(16)/3*((x**5+5*x**3+15*x)*phi(x)+15*P(x)[0])).sqrt()<a('1e-8')
    # Norm suppression away from the diagonal.
    assert a('1.07')-a('1.03')-a(270)*a('1e-4')-a('1e-8')*a('1.07').sqrt()>0
    assert (2*phi(a('.73'))*q(threshold)).sqrt()+(108+50*q(threshold).sqrt())*a('1e-4')/a('1.07').sqrt()+a('1e-8')<a('1.07').sqrt()
    for i in range(730,10000):
        y=(a(i)/1000).union(a(i+1)/1000)
        if i>=750:assert 2*phi(a(i)/1000)*q(y)<a('1.03')
        assert 2*phi(a(i-20)/1000)*q(y)<a('1.06')
    assert (a('1.06')/a('1.07')).sqrt()+a('1e-5')<1
    print("Analytic constants and local estimates passed.",flush=True)
if __name__=='__main__':
 setB([2602,-934,-1074,4620,-857,4919])
 constants()
 C=a('1.07')
 for station in [False,True]:
    for n in range(4):
     for sg in [-1,1]:
        run(n,sg,C,F(3,4),station)
