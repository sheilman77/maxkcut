"""Directed certificate for the slice estimates in Simplex_16_plus.tex, python-flint 0.9.0."""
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

def quad(k,profile,steps=200,reserve=R(0)):
    n,mu,F,m,p,f,A2,A3,c,lam,r,d,tail,Lt=scores(k)
    t,u,b,j,h,g,cap0=map(R,profile);cap=cap0/k
    assert 0<=reserve<1
    N=n*(1-reserve)
    assert g>=2 and u>0 and 3*u*u<N and b>=0 and j>1 and t>0 and 2*t*t<N and t<m[1] and h>1
    assert k>=14 and k<=50 and cap0>=1
    v0=2*(f[1]-t*f[0]-t*p[1]+t*t*p[0])-(m[1]-t)**2/k
    s=t
    g2=(1+s*s)*(p[2]-2*s*p[1]+s*s*p[0])+f[3]-4*s*f[2]+5*s*s*f[1]-2*s**3*f[0]
    assert g2>0
    V=(N+1)/(N+1-t*t); R0=t*N*r/(N+1)
    H=V
    Hrad=g*n
    tailrad=2/Hrad.sqrt()*n*(n+2)*R(3)**(R(n)/2+2)*(-Hrad/3).exp()
    cross=2*V*t*N/(N+1)*c/(n*sqrt2)
    cross0=m[3]-2*m[1]-t*(m[2]-1)+tailrad
    cross1=Hrad-n+2+t*t/3
    J=N/(2*(N-2*s*s))
    K=N/(N-3*u*u)

    assert 2*J>V*V
    R3=m[3]-3*u*m[2]+b*m[1]
    R6=m[6]-6*u*m[5]+(9*u*u+2*b)*m[4]-6*b*u*m[3]+b*b*m[2]-R3*R3
    assert R6>0
    C=2*p[0]-1/R(k)+V*(v0+R0**2)+cross*cross0-N*r*r/(N+1)+J*g2
    C+=k*d*d-A3+K*j*cap*R6/6
    aN=3*(h*h-1);bN=2*h**3;pos=(aN*m[1]-bN)/k-(h*h+2)*phi(2*h)+bN*Q(2*h)
    assert pos>0
    Bdisp=(K*j/(j-1)*(3+b)**2+aN*aN)/6
    Bmass=(K*j/(j-1)*(3*u+R3)**2+bN*bN)/6
    Bmix=(K*j/(j-1)*(3+b)*(3*u+R3)+aN*bN)/6
    D=2*d/sqrt6
    def gradient(y,positive):
        w=Q(y);v=phi(y);yp=y if positive else R(0)
        g1=2*(v-t*w)-2*sq(y-t)*v
        g2p=2*(y-t)*((1+t*t)*w+(y-2*t)*v)-sq(sq(y-t))*v
        rp=(3*sq(yp)-6*u*yp+b) if positive else R(0)
        r0=yp*sq(yp)-3*u*sq(yp)+b*yp-R3
        return -2*v+H*g1+J*g2p+D*(rp+6*u*y-(3+b))+2*K/6*j*cap*r0*rp-2*lam*y
    # y<=-10
    assert t<3 and u<3 and b<25 and abs(R3)<30 and H<2 and J<2 and D>0
    assert 2*lam>2*J*(1+t*t)+D*6*u
    L=2*H*t+2*J*t*(1+t*t)+D*(3+b)+R('1e-10')
    # y>=20
    assert 2*K/6*j*cap*20**4/2>2*lam+1
    for i in range(-10*steps,20*steps):
        y=R(R(2*i+1)/(2*steps),R(1)/(2*steps))
        gy=gradient(y,i>=0)
        assert gy.is_finite()
        L=L.max(-gy)
    L=L.upper();L+=2*H*(m[1]-t)/k+cross*cross1+Lt
    A=n*mu**2-L*m[1]/2;B=(n**3-Bmass)/k**2;C1=L*m[1]/2+Bdisp*F;U=Bmix*F.sqrt()/k;E=C+tail
    assert A>0 and B>0 and C1>0 and U>0 and E>0
    return A,B,C1,U,E
