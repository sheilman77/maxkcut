"""Directed bound on all local comparison constants for 18 through 50 labels."""
from flint import arb as R, ctx
from flint import acb as C
from fractions import Fraction as F
from functools import lru_cache
from csv import DictWriter
ctx.prec=112
def num(x):
    if isinstance(x,R):return x
    x=F(x)
    return R(x.numerator)/x.denominator
if not __debug__:raise RuntimeError("Enable assertions")
sq=R(2).sqrt()
p0=1/(2*R.pi()).sqrt()
def phi(z):return p0*(-z*z/2).exp()
def Phi(z):return (-z/sq).erfc()/2
def lam(z):return phi(z)/Phi(z)
def L(z):
    q=lam(z)
    return q*(q+z)
def B(z):
    q=lam(z)
    v=z+q
    return q*(v*(v+q)-1)
def integ(f,Z=False):
    x=C.integral(lambda z,an:f(z), -14 if Z else -2,14 if Z else 10,
      rel_tol=R('1e-18'),abs_tol=R('1e-20')).real
    return x+R(0,num('1e-25' if Z else '1e-14'))
def Q(j,y):
    return (y/2).gamma_upper(j/R(2),regularized=1)
@lru_cache(None)
def common(k):
    n=k-1
    assert k>=18 and k<=50
    mu=integ(lambda z:k*z*phi(z)*Phi(z)**n,True)
    nu=integ(lambda z:k*z*z*phi(z)*Phi(z)**n,True)
    ranks=[integ(lambda z:phi(z)*Phi((z+1)/sq)**m,True) for m in (n-2,n-1)]
    return mu,nu,ranks
def bad(k,M,W,U,R2):
    n=k-1
    mu,nu,ranks=common(k)
    r=1/R(n);a=1/R(n*n-1).sqrt()
    d0=mu/(sq*n)
    J=(k*(nu-1)/(mu*(n-1)))**2*(n-1)/(2*k)
    beta=num('.14')/n
    d=2*a*d0*(-a*a*J/(4*beta)).exp()
    t=r/(1+r)+a*a/2+beta;D=1-2*t
    assert 0<D<1 and J>0
    A=W*(2*R(k)/(n-1)).sqrt()
    K=(1-r*r)**(-n/R(2))
    p=2*Phi(-M*(D*k/n).sqrt())
    q=2*Phi(-U*(D*k/n).sqrt())
    cut=num('2.6'); assert U>=M>cut*sq
    v=Phi(-(M-cut*sq)*D.sqrt())
    far=q+(1/cut+v)*p+Q(n,R2*D)*2/k+2*Phi(-D.sqrt())*Phi(-A*D.sqrt())
    near=(2*Phi(-(M-1/sq)*(2*D*k/(n-1)).sqrt())+
        (n-1)*q/2*ranks[0]+Q(n-1,(R2-1)*D)*ranks[1]+Phi(-A*D.sqrt()))
    epsilon=k*K*D**(-n/R(2))/d*(far+4*p0*t.exp()*near)
    p=k*(Phi(-M*(R(k)/n).sqrt())+Phi(-U*(R(k)/n).sqrt()))+Q(n,R2)+k*n/2*Phi(-A)
    assert 0<p<num('.001')
    return epsilon,p
