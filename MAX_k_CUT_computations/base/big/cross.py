"""Directed Hermite score remainder, k=51,...,91; python-flint 0.9.0."""
from math import factorial as fac, prod
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
from flint import arb as R,ctx
import json
if not __debug__:raise RuntimeError("Enable Python assertion checks")
ctx.prec=272
def ar(x):
    if isinstance(x,R):return x
    x=Q(x)
    return R(x.numerator)/x.denominator

def upper(x,places=8):
    q=10**places
    return str(Q(int((q*x).upper().ceil().unique_fmpz()),q))

def powr(x,j):
    assert j>=0
    out=R(1)
    for _ in range(j):out*=x
    return out

def mul(a,b):
    c=defaultdict(int)
    for (i,j),x in a.items():
        for (k,l),y in b.items():
            c[i+k,j+l]+=x*y
    return c

@lru_cache(None)
def lam(j):
    # d^j(phi/Phi) as polynomial in y,lambda.
    if j==0:return {(0,1):1}
    c=defaultdict(int)
    for (m,l),x in lam(j-1).items():
        if m:c[m-1,l]+=m*x
        c[m+1,l]-=l*x
        c[m,l+1]-=l*x
    return c

def part(n,q=2):
    if n==0:yield ();return
    for j in range(q,n+1):
        for t in part(n-j,j):yield (j,)+t

def moments(N,kmin,kmax,n=136):
    assert N<=11 and 51<=kmin<=kmax<=91
    # base integral I_{m,0} from -15 to 15; Bernstein ellipse radius 2 on unit intervals.
    pi=R.pi();phi0=1/(2*pi).sqrt();sqrt2=R(2).sqrt()
    w=ar(3)/8
    assert phi0*(w*w/2).exp()<1
    assert 1+w*phi0*(w*w/2).exp()<ar(6)/5
    err=30*8*(ar(6)/5)**91/2**(2*n)+2*phi0*(-ar(225)/2).exp()/15
    assert err<ar('1e-49')
    rule=[R.legendre_p_root(n,j,weight=True)for j in range(n)]
    I={k:{(m,0):R(0) for m in range(1,N+2)}for k in range(kmin,kmax+1)}
    for i in range(-15,15):
        for y,w in rule:
            t=(2*i+1+y)/2
            P=(-t/sqrt2).erfc()/2;phi=phi0*(-t*t/2).exp()
            assert P>0 and phi>0
            val=w*P**kmin/2
            L=phi/P
            for m in range(1,N+2):
                val*=L
                b=val
                for k in range(kmin,kmax+1):
                    I[k][m,0]+=b
                    b*=P
    for k,U in I.items():
        for m in range(1,N+2):
            U[m,0]+=R(0,err)
        for j in range(1,N+1):
            for m in range(1,N+2-j):
                U[m,j]=((j-1)*U.get((m,j-2),R(0))+(k-m)*U[m+1,j-1])/m
    return I

def coeffs(k,U,N):
    out={}
    for j in range(1,N+1):
        # 2 r^{d-3} coeff z^{d-j} of (1-z²)^(-j/2)
        w=sum(Q(2,(k-1)**(j+2*i-3))*Q(prod(j+2*l for l in range(i)),2**i*fac(i)) for i in range((N-j)//2+1) if j+2*i>=3)
        for b in range(1,j+1):
            for p in part(j-b):
                v=lam(b)
                for h in p:v=mul(v,lam(h-1))
                val=sum(x*U[l,m] for (m,l),x in v.items())
                val*=ar(w)/(fac(b)*prod(fac(i)for i in p)*prod(fac(p.count(i))for i in set(p)))
                assert val.is_finite() and val.rad()<ar('1e-25')
                assert (b,p) not in out
                out[b,p]=val
    return out

def tail(k,N):
    t=ar(N)/(5*k);r=ar(1)/(k-1)
    root=R(k).sqrt()
    ratio=ar(11)/10*r/t.sqrt()
    assert 10<=N+1 and ratio<1
    return (2/root*R(N+1).sqrt()*r**(N-2)*t.sqrt()**(-N)*(1-t*t)**(-ar(k)/4)*(t*5*k/(2+2*t)).exp()/(1-ratio))

def ib(a,b):
    assert a<=b
    return ar(a).union(ar(b))

def range_bound(k,N,C,cap=Q(78,100)):
    M=Q(15,2)
    rem=tail(k,N)
    assert rem.is_finite()
    cap=ar(cap)
    nxt=[(Q(0),M,-M,M,0)]
    leaves=pruned=deepest=0
    hit=R(0)
    while nxt:
        a,b,c,d,dep=nxt.pop()
        deepest=max(dep,deepest)
        if c>b or a-d>18:
            pruned+=1;continue
        d=min(b,d)
        L=max(Q(0),a+c,-b-d)**2/(k-2)
        H=3*(k-1)-a*a-max(Q(0),c,-d)**2
        if H<L:
            pruned+=1;continue
        edge=min(M,18-a)
        W=ib(L,H)
        u=ib(a,b);v=ib(c,d)
        hp={1:R(1)}
        pw={};u0=R(1);v0=R(1)
        e=ar(edge);m=ar(max(edge,b));z=ar(b)
        for j in range(1,N):
            u0*=u;v0*=v
            hp[j+1]=u*hp[j]+v0
            if j==1:continue
            if j==2:factor=R(1)
            elif j%2:factor=(-powr(e,j-2)).union(powr(z,j-2))
            else:factor=R(0).union(powr(m,j-2))
            pw[j]=u0+v0+factor*W
        val=rem
        for (l,p),x in C.items():
            q=x*hp[l]
            for j in p:q*=pw[j]
            val+=q
        assert val.is_finite()
        if val<cap:
            leaves+=1
            if val.upper()>hit:hit=val.upper()
            continue
        if dep>=52:
            raise ValueError((k,a,b,c,d,L,H,dep,val,leaves))
        if b-a>d-c:
            mid=(a+b)/2
            nxt.extend([(a,mid,c,d,dep+1),(mid,b,c,d,dep+1)])
        else:
            mid=(c+d)/2
            nxt.extend([(a,b,c,mid,dep+1),(a,b,mid,d,dep+1)])
    return dict(k=k,N=N,pruned=pruned,leaves=leaves,depth=deepest,
                incl_tail=upper(hit),tail=upper(rem,12))

if __name__=='__main__':
    p=ar(182)/9*(-ar(81)/2).exp()/(2*R.pi()).sqrt()+(-ar(51)/2*(4-ar(5).log())).exp()
    assert p<ar('2.1e-17')
    assert 2*ar(2).sqrt()*ar('2.1e-17')**(ar(15)/16)*225/(50-ar(15).sqrt())<ar('3.2e-15')
    assert 4/(2*R.pi()).sqrt()*ar(6).sqrt()*(ar(6)/5)**ar('2.5')/2500<ar('0.00247')
    N=10
    kmin=51;kmax=91
    U=moments(N,kmin,kmax)
    out=[]
    for k in range(kmin,kmax+1):
        cap=Q("0.56")
        o=range_bound(k,N,coeffs(k,U[k],N),cap)
        out.append(o)
        print(o,flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=1)+'\n')
