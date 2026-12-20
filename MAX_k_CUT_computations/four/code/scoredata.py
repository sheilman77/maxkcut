"""Generate rational enclosures for 4-label score Taylor coefficients and Gaussian hat integrals."""
from math import factorial,comb
from functools import lru_cache
from collections import defaultdict
from flint import arb,ctx
from fractions import Fraction as Q
import sys,time
ctx.prec=320
def ar(q):
    if isinstance(q,arb):return q
    q=Q(q);return arb(q.numerator)/q.denominator
def up(t):
    return int(t.upper().ceil().unique_fmpz())
def dn(t):
    return int(t.lower().floor().unique_fmpz())
pi=arb.pi();sqrt2=arb(2).sqrt()
alph=(-ar(1)/3).acos()/(pi*pi.sqrt())
N=35
rad=7
SW=2**44;SF=2**52
@lru_cache(None)
def J(q,m):
    assert 2<=q<=4 and m>=0
    if m==0:return [None,None,alph/4,1/(4*pi*arb(3).sqrt()),1/(4*sqrt2*pi*pi.sqrt())][q]
    return (((m-1)*J(q,m-2) if m>=2 else arb(0))+((4-q)*J(q+1,m-1) if q<4 else arb(0)))/q
@lru_cache(None)
def H(n):
    if n==0:return [1]
    p=[0]+H(n-1)
    if n>=2:
        for j,v in enumerate(H(n-2)):p[j]-=(n-1)*v
    return p
@lru_cache(None)
def M(abc):
    poly=[1]
    for n in abc:
        prod=[0]*(len(poly)+n-1)
        for j,x in enumerate(H(n-1)):
            for k,y in enumerate(poly):prod[j+k]+=x*y
        poly=prod
    return sum(x*J(1+len(abc),j) for j,x in enumerate(poly) if x)*(-1)**(sum(abc)-len(abc))
@lru_cache(None)
def expand(b,c,l):
    return sum(comb(b,j)*comb(c,l-j)*(-1)**(l-j) for j in range(l+1))
def coeffs():
    # P(u,w,z) = 3 [Pr(Y in C_j) - Pr(Y in C_i)]
    # Pr(Y in C_j)=integral phi(y) Phi(y+u/2) Phi(y+T+z/4) Phi(y+T-z/4) where T=u/4-w/sqrt(8).
    # By symmetry we retain odd u, even z, factor 6.
    A=defaultdict(arb)
    for n in range(1,N+1):
        for a in range(n+1):
            for b in range(n-a+1):
                c=n-a-b
                if c<b: continue
                m=M(tuple(sorted(x for x in [a,b,c] if x)))*6*(1 if c==b else 2)/(factorial(a)*factorial(b)*factorial(c))*(4**a)
                for l in range(0,b+c+1,2):
                    A[a,n-a-l,l]+=m*(2**l)*expand(b,c,l)
    B=defaultdict(arb)
    for (a,j,l),m in A.items():
        for k in range((a+j+1)%2,j+1,2):
            B[a+j-k,k,l]+=m*comb(j,k)*(2**(j-k))*(-2*sqrt2)**k
    # B entries in variables u/8,w/8,z/8
    assert B[1,0,0].overlaps(8*alph*sqrt2*3/arb(8).sqrt())
    E={}
    for key,b in B.items():
        bb=dn(b*SF)
        assert abs(b*SF-bb)<2
        E[key]=bb
    assert 4*len(E)<10**5 and sum(abs(t) for t in E.values())<2**82
    print("terms",len(E),"l1",sum(abs(t) for t in E.values())/SF,flush=True)
    return E
def make(grid):
    assert grid in (16,32,64,128,256)
    y=ar(rad**2)/8
    rem=3*(y**(N+1)/factorial(N+1)/(1-y/(N+2))).sqrt()
    delta=ar(1)/grid
    interp=ar(9)/64*delta**2
    sw=up(alph*sqrt2*SF)/SF
    k=up(alph*sqrt2*SF)
    print("Taylor remainder",rem.str(8),"interpolation error",interp.str(8),flush=True)
    R=rad*grid
    # The grid covers the ball r<=rad-sqrt(3)h. A tail bound extends any linear tilt with ||s||<=.125, lambda<=1.
    l=ar(rad)-arb(3).sqrt()*delta
    tail=(2/pi).sqrt()*(l*l+2)*(-l*l/2).exp()
    phi=lambda i:(-(delta*i)**2/2).exp()/(2*pi).sqrt()
    Phi=lambda i:(1+(delta*i/sqrt2).erf())/2
    def wt(i,dir):
        # integrate decreasing linear hat on [i,i+dir]
        return (dir+i)*(Phi(i+dir)-Phi(i))-(phi(i)-phi(i+dir))*grid
    # For dir=-1: ((x-x_{i-1})/h) integral; phi(i-1)-phi(i) -(i-1)*(Phi(i)-Phi(i-1)).
    W=[up((wt(i,1)+wt(i,-1))*SW) for i in range(R+1)]
    assert all(0<w<=SW//(2*grid) for w in W)
    V=coeffs()
    with open("score-grid-%s.in"%grid,'w') as f:
        print(N,rad,grid,k,up((rem+interp)*SF)+10**5,up(tail*SF),file=f)
        print(*W,file=f)
        print(len(V),file=f)
        for key,x in sorted(V.items()):print(*key,x,file=f)
if __name__=='__main__':
    for a in sys.argv[1:]:make(int(a))
