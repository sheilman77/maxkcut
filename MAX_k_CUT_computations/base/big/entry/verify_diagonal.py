"""Directed verification of separated diagonal width. Requires python-flint."""
from flint import arb as A,ctx
import math,sys,csv
ctx.prec=112
from bisect import bisect_right
from verify_slices import Q,phi,upper
ctx.prec=112
def pos(x):return x.max(A(0))
def box(a,b):return A(a).union(A(b))
def lookup():
    # y = x + inverse Mills ratio; Lambda increasing and B=-Lambda'' decreasing
    # Square grid x mapped to y tables. Coarser spacing harmless for x near 0 or 14.
    yp=[]; tab=[]
    for j in range(-20000,14001):
        x=A(j)/1000
        P=Q(-x); q=phi(x)/P; y=x+q; D=y*q
        assert 0<D<1
        yp.append(float(y));tab.append((y,P.log()+q*q/2,D/(1-D)))
    def f(a):
        j=bisect_right(yp,float(a))-1
        while j>=0 and not tab[j][0]<=a:j-=1
        if j<0:raise ValueError(a)
        return tab[j][1:]
    return f
def det(A):return str(A)[:16]
def lower(z,places=7):return -upper(-z,places)
def pieces(lo,hi):
    if lo==0:
        regs=[(0,10,1),(10,25,1),(25,40,1),(40,52,1),(52,67,1),(67,81,1),(81,100,1),
              (100,120,1),(120,150,2),(150,190,2),(190,300,5),(300,600,10),(600,1600,20)]
    else:regs=[(lo,100,2),(100,hi,2)]
    for l,h,j in regs:
        yield l,h,j
def one(kl,kh,a,lo=0,hi=1600,mesh=100):
    assert 51<=kl<=kh<=91
    a=A(a)
    n0=1-1/box(kl,kh)
    x_num=0 if lo>0 else 78 if kl<63 else 93
    xj,rem=divmod(x_num*mesh,100)
    assert mesh>0 and not rem
    nodes=[]
    for j in range(xj,10*mesh):
        x=box(A(j)/mesh,A(j+1)/mesh)
        P=Q(-x)
        # monotonicity reduces the lower bound loss to actual endpoint values
        q=phi(x)/P
        v=x+q
        C=P.log()+q*q/2
        wu=P**box(kl,kh)/mesh
        nodes.append((x,v,q,C,wu))
    result=[]
    for l,h,dj in pieces(lo,hi):
        total=A(1000);arg=None
        for j in range(l,h,dj):
            ell=box(A(j)/100,A(j+dj)/100)
            rho=ell-1
            D=(ell+1)*n0
            sigma=(n0*ell*ell+1-n0).sqrt()
            dr=rho*D
            alpha=a if j<100 else 2*a/(ell+1)
            pr=alpha*dr
            width=A(0)
            for x,v,q,C,wu in nodes:
                if j<67 or j>=150:
                    y=(v+pr)/sigma
                    m0,_=tab(y)
                    L=(m0-C+q*dr*(v/2-alpha))/(rho**2)
                else:
                    delta=D*(alpha-v/(1+sigma))/sigma
                    y=(v+pr)/sigma
                    beta=tab(v.min(y))[1]
                    if 67<=j<81 or lo>0:
                        beta=sum((7-2*i)*tab(((4-i)*v+i*y).min((3-i)*v+(i+1)*y)/4)[1] for i in range(4))/16
                    # first order plus explicit inverse-profile curvature
                    G=D**2/(sigma*(1+sigma))*(v*(2+sigma)/(2*(1+sigma))-alpha)
                    L=q*G-beta*delta*delta/2
                width+=wu*L
            if j>=150:
                z=(10+pr)/sigma
                cost=sigma*(phi(z)-z*Q(z))/(rho**2)
                width-=cost
            cur=2*box(kl,kh)/mu*width
            assert cur.is_finite()
            if float(cur.lower())<float(total.lower()):arg=j
            total=total.min(cur)
        print(kl,kh,l,h,'coef',lower(total),'arg',arg,flush=True)
        result.append(total)
    return result
if __name__=='__main__':
    # Test the first wide block. batch.py and near.py cover all blocks.
    tab=lookup()
    with open('slices.csv') as f:
        rows=list(csv.DictReader(f))
    mu=box(A(rows[0]['mu'])-A('1e-10'),A(rows[2]['mu']))
    one(51,53,'1.147')
