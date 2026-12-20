from flint import acb as C, arb as T, ctx
from fractions import Fraction as F
from functools import lru_cache
import sys
if not __debug__:raise RuntimeError("Enable assertions")
ctx.prec=100
def rat(x):
    if isinstance(x,T):return x
    x=F(x)
    return T(x.numerator)/x.denominator
p0=1/(2*T.pi()).sqrt()
sq=T(2).sqrt()
def phi(z):return p0*(-z*z/2).exp()
def Phi(z):return (-z/sq).erfc()/2
def lam(z):return phi(z)/Phi(z)
def L(z):
    q=lam(z)
    return q*(q+z)
def J(z):
    q=lam(z)
    return q*((q+z)*(2*q+z)-1)
def common(k):
    n=k-1
    assert 8<=k<=17
    def integ(j):
        return C.integral(lambda z,an:k*z**j*phi(z)*Phi(z)**n,-14,14,abs_tol=T('1e-17'),rel_tol=T('1e-16')).real+T(0,rat('1e-28'))
    mu,nu=integ(1),integ(2)
    assert mu>1 and nu>2
    return n,1/T(n*n-1).sqrt(),mu,nu,(nu-1)*k/(n*(n-1))
common_cached=lru_cache(None)(common)
