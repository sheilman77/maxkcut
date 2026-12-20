"""Directed certificate for the slice estimates in slices.tex, python-flint 0.9.0."""
from flint import arb as R, acb, ctx
import sys, csv
ctx.prec=128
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
    if places==12:assert z*m>n-1
    from decimal import Decimal
    assert Decimal(str(n/m))*m==n
    return n/m

def moments(k,t):
    n=k-1; e=1/R(n); b=(1-e).sqrt(); a=(1+e).sqrt()
    def inte(f,end=R(14)):
        def f1(z,analytic):return k*phi(z)*Q(-z)**n*f(z*a)
        r=acb.integral(f1,-14,end,rel_tol=R('1e-23'),abs_tol=R('1e-23')).real
        assert r.is_finite() and r.rad()<R('1e-17')
        return r+R(0,'1e-27') # Gaussian tail outside [-14,14] for all integrands
    raw=[R(1)]+[inte(lambda x:x**j) for j in range(1,7)]
    m=raw.copy()
    for j in range(2,7):
        # deconvolve monomials through x-e D
        from math import comb, factorial
        m[j]=raw[j]-sum(comb(j,i)*m[j-i]*e**(i//2)*factorial(i)/(2**(i//2)*factorial(i//2)) for i in range(2,j+1,2))
    # Q(Y), Y Q(Y), Y^2 Q(Y) and phi(Y), Y phi(Y), Y^2 phi(Y)
    f=[inte(lambda x:x**j*phi(x/b)/b) for j in range(3)]
    p=[inte(lambda x:x**j*Q(x/b)) for j in range(3)]
    M=1+e/b**2
    pp=[p[0],p[1]+e*f[0],p[2]-e*p[0]+e*(1+M)*f[1]]
    ff=[f[0],M*f[1],M**2*f[2]-e*M*f[0]]
    stop=inte(lambda x:t-x,t/a)
    return [v/a**j for j,v in enumerate(raw)],m,pp,ff,stop


from flint import arb_mat
from functools import lru_cache

@lru_cache(None)
def scores(k):
    n=k-1
    raw,m,p,f,_=moments(k,R(0))
    mu,nu,xi,om=raw[1:5]
    F=mu**2/n
    A=(k*(n+2)*xi-3*(n*n+2*n+2)*mu)/(6*n*(n-2)*(n-1))
    B=((2*n*n+4*n-1)*mu-n*k*xi)/(2*n*(n-2)*(n-1)*k)
    A3=A*(xi-3*mu)-B*mu
    c=n*(m[2]-1)/(sqrt2*k*(n-1))
    r=(R(k)*(n-1)).sqrt()*c/n
    d=(m[3]-3*m[1])/(sqrt6*k)

    assert d>0 and c>0
    lam=sqrt2*n*c
    # extra phi(Y) moment deconvolution 
    e=R(1)/n; b=(1-e).sqrt(); a=(1+e).sqrt()
    F3=acb.integral(lambda z,aa:k*phi(z)*Q(-z)**n*(z*a)**3*phi(z*a/b)/b,-14,14,
                    rel_tol=R('1e-23'),abs_tol=R('1e-23')).real+R(0,'1e-27')
    M=1+e/b**2
    f.append(M**3*F3-3*e*M*f[1])
    A2=c*c*k*(n-1)/n
    from flint import arb_mat
    g11=R(24*n*(n-1)*(n*n+1))/k**3
    g12=R(24*n*n*(n-1))/k**2
    g22=R(4*(n+4)*n*(n-1))/k
    g23=R(12*n*(n-1))/k
    g33=R(6*n*(n-1)*(n+3))/k
    G=arb_mat([[g11,g12,g12],[g12,g22,g23],[g12,g23,g33]])
    b4=arb_mat([[om-6*nu+3],[-2*(nu-1)],[-2*(nu-1)]])
    A4=(b4.transpose()*G.inv()*b4)[0,0]
    even6=R('0.5')-1/R(k)-A2-A4

    h=R('4.0'); lip=4*h**3-12*h
    trunc=k*((h**3-3*h)*phi(h)-(h**4-6*h*h+3)*Q(h)-lip*(phi(h)-h*Q(h)))
    a4=m[4]-6*m[2]+3
    assert even6>0 and trunc>0
    if not a4>2*trunc:a4=R(0)
    tail=(A4-(a4*a4-2*a4*trunc)/(24*k))/n+R('0.5')/n**2+even6/n**3
    Lt=2*a4*lip/(24*k*n)
    assert tail>0 and mu>1 and a4>=0
    return n,mu,F,m,p,f,A2,A3,c,lam,r,d,tail,Lt

