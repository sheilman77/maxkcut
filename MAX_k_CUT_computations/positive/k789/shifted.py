"""Interval proof of the first three Hermite moments inequality. Requires python-flint."""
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
def p(x):return (arb(1),x,(x*x-1)/r2)
def dp(x):return (arb(0),arb(1),x*r2)
def P(x):
 v=phi(x)
 return ((x/r2).erfc()/2,v,x*v/r2)
M=[[a(z)/1000 for z in row]for row in ((1026,-62,170),(-62,1153,-419),(170,-419,1153))]
def prod(v):
    return [sum(x*y for x,y in zip(row,v))for row in M]
def dot(v,w):return sum(i*j for i,j in zip(v,w))
def quadratic(v):return dot(v,prod(v))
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
                for j in range(3):g[i][j]=g[i][j].union(m[i][j])
    return X,g[0],g[1],g[2]
def weight(l,r):
    # Scheduling affects only the order of splitting.
    m=max(l,-r)
    return (r-l)/(64 if m>=5 else 16 if m>=4 else 4 if m>=3 else 1)
def ders(x):
    f=[phi(x)]
    f.append(-x*f[0])
    for i in range(1,6):f.append(-x*f[i]-i*f[i-1])
    return f
def single(c,z,area):
    h=z-c
    k=h*h
    f=ders((z+c)/2)
    g=ders(area)
    w=[f[j]+k*(f[j+2]/24+k*g[j+4]/1920) for j in range(3)]
    w[1]=-w[1]; w[2]=w[2]/r2
    d=f[0]/2+h*f[1]/12+k*(f[2]/48+h*f[3]/480+k*g[4]/3840)
    return quadratic(w)<a('1.169')*d

def run(n,sg,C):
 st=time.monotonic()
 root=[(F(0),F(26,5))]+[(F(-8),F(8))]*n
 seq=[(root,0)]
 # Tails trimmed off can change L2 norm by at most 5e-8.
 eps=arb(0,a('5e-8'))
 count=0;records=[0]*8;depth=0
 signs=[sg*(-1)**i for i in range(n)]
 base=[arb(int(sg==-1)),arb(0),arb(0)]
 while seq:
    r,h=seq.pop()
    count+=1;depth=max(depth,h)
    if h>100 or (count%500000==0):
        print(count,h,npdisplay(r),records,time.monotonic()-st,flush=True)
        if h>100:raise Exception(r)
    c,pv,pdv,v=box(*r[0])
    roots=[box(*z)for z in r[1:]]
    w=[x-y+eps for x,y in zip(base,v)]
    for t,(_,_,_,val) in zip(signs,roots):
        for j in range(3):w[j]+=t*val[j]
    if n==1 and sg==1:
        ll=min(r[0][0],r[1][0])
        uu=max(r[0][1],r[1][1])
        X,V,_,Y=box(ll,uu)
        if 2*Y[1]*quadratic(V)<a('1.169') or (uu-ll<=1 and single(c,roots[0][0],X)):
            records[6]+=1;continue
    b=prod(w)
    if (dot(w,b)<a('0.000001')):
        records[0]+=1;continue
    if dot(w,b)<C*(c*w[0]-w[1]):
        records[1]+=1;continue
    if r[0][0]>0 and 0 not in 2*v[1]*dot(pv,b)-C*w[0]:
        records[2]+=1;continue
    if any(0 not in 2*dot(pv0,b)+C*(z-c)for z,pv0,_,_ in roots):
        records[3]+=1;continue
    if any(t*(C+2*dot(pv1,b))<2*val[1]*quadratic(pv0)for t,(z,pv0,pv1,val)in zip(signs,roots)):
        records[4]+=1;continue
    if n>1:
        if any(0 not in C+2*dot(box(r[k][0],r[k+1][1])[2],b) for k in range(1,n)):
            records[5]+=1;continue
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
    from flint import arb_mat
    def pd(B):
        for j in range(1,len(B)+1):
            assert arb_mat([row[:j]for row in B[:j]]).det()>0
    def lower(d):
        pd([[M[i][j]-a(d[i])*(i==j)for j in range(3)]for i in range(3)])
    lower([1,0,0])
    lower([1,1,0])
    lower(['.71']*3)
    pd([[M[i][j]-(a(0)if i==1 else a(1))*(i==j)for j in (1,2)]for i in (1,2)])
    pd([[a('1.62')*(i==j)-M[i][j]for j in range(3)]for i in range(3)])
    for i in range(35000):
        x=a(i).union(a(i+1))/10000
        assert 2*phi(x)*quadratic(p(x))<a('1.156')
    assert 2*phi(a(0))*quadratic(p(a(0)))<a('1.09')
    assert 2*phi(a('3.5'))*quadratic(p(a('3.5')))<a('.13')
    assert 24*a('1.62')/a('.71')<a('3.5')**4
    x=a(5)
    assert (2*dot(p(x),p(x))*phi(x)).sqrt()+a('1.3')*((x**4+4*x**2+8)*phi(x)).sqrt()<a('.13')
    assert a('1.62')*(a(10)/17+a('.13')**2)+a('.13')<C
    x=a(8)
    assert (2*P(x)[0]).sqrt()<a('5e-8')
    assert (2*a('1.62')*P(x)[0]).sqrt()<a('6e-8')
    assert a('1.62')*(1+a('13.2')**2/a(2))<144
    assert a('1.62')*(1+8**2/a(2))<64
    assert (6*((x**3+3*x)*phi(x)+3*P(x)[0])).sqrt()<a('1e-5')
    assert (a('1.156')+a('.012'))/C+a('1e-5')/C.sqrt()<1
    assert (a('1.09')/C).sqrt()+a('.008')/C+a('1e-5')/C.sqrt()<1
    assert a('1.169')<C*(1-a('6e-5'))**2
if __name__=='__main__':
 C=a('1.17')
 constants(C)
 for n in range(3):
    for sg in [1,-1]:run(n,sg,C)
