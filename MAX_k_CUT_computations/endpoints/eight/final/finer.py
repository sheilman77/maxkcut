import sys

from flint import arb as A, ctx, acb

ctx.prec=128
R=A
sqrt2=R(2).sqrt()
sqrt6=R(6).sqrt()
norm=1/(2*R.pi()).sqrt()
def phi(z):return norm*(-z*z/2).exp()
def Q(z):return (z/sqrt2).erfc()/2
def sq(z):return z*z
def upper(z,places=8):
    assert z.is_finite()
    m=10**places
    n=int((z*m).upper().ceil().unique_fmpz())
    pass
    from decimal import Decimal
    assert Decimal(str(n/m))*m==n
    return n/m


def mu(k):
    return acb.integral(lambda z,analytic:k*phi(z)*Q(-z)**(k-1)*z,-14,14,
                        rel_tol=A('1e-23'),abs_tol=A('1e-23')).real+A(0,'1e-27')
def box(a,b):return A(a).union(A(b))
def data(x):
    P=Q(-x); q=phi(x)/P; y=x+q; D=y*q
    assert 0<D<1
    return y,P.log()+q*q/2,q,D/(1-D)
def lookup(mesh=500):
    from bisect import bisect_right
    yp=[]; vals=[]
    for j in range(-50*mesh,17*mesh+1):
        v=data(A(j)/mesh)
        yp.append(float(v[0]));vals.append(v)
    def f(a):
        j=bisect_right(yp,float(a.lower()))-1
        while j>=0 and not vals[j][0]<=a:j-=1
        if j<0:raise ValueError(a)
        return j,vals[j]
    return f
def rem(l0,b):
    i,(x,u,q,B)=l0
    j,(y,v,_,_)=tab(b)
    if i==j:return B/2
    return (u+q*(y-x)-v)/((y-x)*(y-x))
def nodes(l,h,x0,mesh=100,prec=24):
    result=[]
    nx=round(float(x0)*mesh)
    assert abs(A(nx)/mesh-x0)<A('1e-10')
    x0=A(nx)/mesh
    xs=list(range(nx,5*mesh))
    xs+=list(range(5*mesh,prec*mesh,mesh//10))+[prec*mesh]
    for i,j in zip(xs,xs[1:]):
        z=A(j)/mesh; x=A(i)/mesh
        L,C,q,_=data(x)
        V,c,*_=data(z)
        B=Q(-z)**l*(z-x)
        result.append((box(L,V),tab(L),B,c,Q(-x)**h*(z-x)))
    return result

from functools import lru_cache
mu=lru_cache(None)(mu)

def table(k,alpha,mesh=1200,m=500):
 p=A(k-1)/k
 M=mu(k)
 a=A(alpha)
 x0=A('-1.3')
 grid=nodes(k,k,x0,mesh)
 V0=data(x0)[0]
 assert 0<V0<2
 assert 0<a<2
 for j in range(-m*2//5,m*2//5):
    r0=1+A(j)/m;r1=1+A(j+1)/m
    r=box(r0,r1)
    sig=lambda r:(1+p*(r*r-1)).sqrt()
    ratio=lambda r:(r+1)/(1+sig(r))
    R=box(ratio(r0),ratio(r1))
    s=box(sig(r0),sig(r1))
    pr=p*a*(r-1)
    assert pr+V0>0
    w=A(0)
    for V,LV,weight,c,f in grid:
        delta=p/s*(a-R*V)
        y=(V+pr)/s
        w+=weight*delta*delta*rem(LV,y)
    main=p*R**2+2*p*R/s*(R-p*a/M)
    sub=p**2*(r+1)**2/s/(1+s)*2/M*Q(-x0)**k*(V0*(2+s)/(2*(1+s))).max(A(0))
    bound=main-sub-2*k/M*w-A("1e-20")
    assert (24+pr)/s>12
    assert bound.is_finite()
    print(k,alpha,j,m,-upper(-bound,7),flush=True)
if __name__=="__main__":
 import sys
 tab=lookup(2400)
 for k in map(int,sys.argv[2:]):
  table(k,sys.argv[1])
