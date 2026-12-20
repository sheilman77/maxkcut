"""Balanced global estimates for positive correlation.
"""
from collections import Counter
from functools import cache
from math import factorial
from pathlib import Path
import json
import sys
from flint import arb as R, acb, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 128
SQ2 = R(2).sqrt()
NORM = 1/(2*R.pi()).sqrt()
def phi(x):
    return NORM*(-x*x/2).exp()
def Phi(x):
    return (-x/SQ2).erfc()/2
def H(x,j):
    a,b = 0,1
    for i in range(j):
        a,b = b,x*b-i*a
    return b
def integrate(f):
    eps = R('1e-22')
    ans = acb.integral(f,-14,14,rel_tol=eps,abs_tol=eps).real+R(0,'1e-26')
    assert ans.is_finite() and ans.rad() < R('1e-17')
    return ans
def partitions(m,start=1):
    if m == 0:
        yield ()
    for i in range(start,m+1):
        for y in partitions(m-i,i):
            yield (i,)+y
def weight(k,j):
    n = k-1
    out = R(0)
    for d in range(j+1):
        for beta in partitions(j-d):
            s = len(beta)
            if s > n:
                continue
            def f(x,analytic):
                val = H(x,d)
                for b in beta:
                    val *= H(x,b-1)
                return val*phi(x)**(s+1)*Phi(x)**(n-s)
            q = integrate(f)
            count = factorial(n)//factorial(n-s)
            for m in Counter(beta).values():
                count //= factorial(m)
            value = q*q*count/factorial(d)
            for b in beta:
                value /= factorial(b)
            out += value
    return out*k

@cache
def reference(k):
    n = k-1
    mu = integrate(lambda x,a:k*x*phi(x)*Phi(x)**n)
    nu = integrate(lambda x,a:k*x*x*phi(x)*Phi(x)**n)
    F = mu**2/n
    m = mu*(R(k)/n).sqrt()
    lam = n*(nu-1)/(n-1)
    A2,A3,A4,A5 = (weight(k,j) for j in range(2,6))
    assert mu > 1 and lam > 0 and A2 > 0 and A3 > 0
    assert A4 > 0 and A5 > 0 and F+A3+A5 < R('.5')
    return n,mu,F,m,lam,A2,A3,A4,A5

def tail(x):
    return Phi(-x)
@cache
def basis(k):
    n,mu,F,m,lam,A2,A3,A4,A5 = reference(k)
    a,b = (1+1/R(n)).sqrt(),(1-1/R(n)).sqrt()
    def avg(f):
        return integrate(lambda x,analytic:k*phi(x)*Phi(x)**n*f(x*a))
    Q = avg(lambda x:tail(x/b))
    f = avg(lambda x:phi(x/b)/b)
    yq = avg(lambda x:x*tail(x/b))+f/n
    yf = avg(lambda x:x*phi(x/b)/b**3)
    m2 = 1+lam*k*(n-1)/(n*n)
    v = 2*Q-1/R(k)
    cross = f+yq-m/k
    base = 2*(Q+yf)-1/R(k)-F+(m2-1)**2/(2*k)-A2
    assert Q > 0 and cross > 0 and v > 0
    return m2,v,cross,base

@cache
def borell(k,ts):
    n,mu,F,m,lam,A2,A3,*_ = reference(k)
    t = R(ts)
    p = (2/R(k)-1).erfinv()*SQ2
    ep = R('1e-23')
    J = acb.integral(lambda y,a:(-p*p/(1+y.sin())).exp(),
                     0,t.asin(),rel_tol=ep,abs_tol=ep).real
    B = (J*k/(2*t*R.pi())-F)/t-A2
    assert 0 < t < 1 and B > t*A3 > 0
    return B

@cache
def cdf(k,h,L):
    f = [R(1)]*(L+1)
    for j in range(2,k+1):
        s = (R(k*(k-1))/(j*(j-1))).sqrt()*R(h)/L
        z = R(0)
        for i in range(1,L+1):
            z += s*j*phi((i-1)*s)*f[i]
            f[i] = z.min(1)
    return f

def negative_correction(t,y):
    b = t + 1/(t-y)
    return 2*(t-y)*(phi(b)-b*tail(b))

@cache
def triangle(k,ts):
    m2,v,cross,base = basis(k)
    t = R(ts)
    assert 0 < t < 2
    bins = 200
    upper = cdf(k,ts,bins)
    c0 = R(0)
    extra = R(0)
    for i in range(bins,0,-1):
        c1 = negative_correction(t,t*(i-1)/bins)
        assert c1 > c0
        extra += upper[i]*(c1-c0)
        c0 = c1
    return base+v*t*t-2*cross*t+extra

@cache
def slope(k,ts,hs,kap0):
    n,mu,F,m,*_ = reference(k)
    m2,v,cross,base = basis(k)
    s = (2*(k*phi(R(0))/m).log()).sqrt()
    d = m2-m*m
    a = s*m+k*tail(s)-m2
    kap = a-d+R(kap0)
    q0 = (1-1/R(k)).erfinv()*SQ2
    q1 = (1-2/R(k)).erfinv()*SQ2
    qmax = 2*k*q0*phi(q0)+1-m2
    umax = a+s*(k*phi(q1)-m)
    tau = (qmax+umax-kap).max(0)/(2*k)
    lam = (kap+2*(m2-1))/(2*k)
    assert tau > 0 and lam > 0 and s > 0
    t,h = R(ts),R(hs)
    def g(x):
        return 2*((1+t*t+t*x)*Phi(x)-(x+t)*phi(x))+negative_correction(t,-x)+lam*x*x+tau*x*(x+s)
    c = R('.1')
    ph = phi(R(0))
    pos = t + 2*(t*t+2/R(1).exp())*ph+2*phi(t+1/t)
    start = 2*(t*Phi(c)+(t+c)**2*ph+phi(t)-t*tail(t))+2*lam*c+tau*(2*c+s)
    L = start.max(pos)
    count = 3000
    dx = (h-c)/count
    assert h > 2
    g0 = g(R(0))
    for i in range(count):
        x = c+i*dx
        L = L.max((g(x+dx)-g0)/x)
    linear = (2*(t+(t+h)**2*phi(h)+phi(t)-t*tail(t))+2*(lam+tau)*h+tau*s-L).max(0)
    cost = k*(linear*(phi(h)-h*tail(h))+(lam+tau)*((1+h*h)*tail(h)-h*phi(h)))
    return L,cost,s,d,a,kap

def quad(k,m,M,s,d,a,kap,beta):
    assert M>4*m*m and M>s*s
    l = d*d+d*kap+(2*m*(2*d+kap)+beta)**2/(4*(M-4*m*m))
    u = a*a-kap*a+(s*(2*a-kap)-beta)**2/(4*(M-s*s))
    return l.max(u)/(2*k)

defaults = {
    5:('.75','16','-.422'),6:('.85','16','-.472'),7:('.93','16','-.52'),
    8:('1','16','-.568'),9:('1.06','16','-.614'),
    10:('1.11','16','-.660'),11:('1.15','16','-.706'),
    12:('1.20','16','-.753'),13:('1.23','16','-.801'),
    14:('1.27','16','-.849'),15:('1.30','16','-.899'),
}
@cache
def borell_odd(k,ts):
    n,mu,F,m,lam,A2,A3,*_ = reference(k)
    t = R(ts)
    p = (2/R(k)-1).erfinv()*SQ2
    ep = R('1e-23')
    J = acb.integral(lambda y,a:(-p*p/(1+y.sin())).exp(),
                     -t.asin(),t.asin(),rel_tol=ep,abs_tol=ep).real
    B = (J*k/(4*t*R.pi())-F)/(t*t)-A3
    assert 0 < t < 1 and B > 0
    return B

def result(k,rho,ts=None,Ms=None,bs=None,kap0='0',hs='4.2',theta='.7',trace=False,odd=False):
    assert 5 <= k <= 15 and ctx.prec >= 110
    n,mu,F,m,_,A2,A3,*_ = reference(k)
    if ts is None:
        ts,Ms,bs = defaults[k]
    t,M,beta = map(R,(ts,Ms,bs))
    L,cost,s,d,a,kap = slope(k,ts,hs,kap0)
    c = quad(k,m,M,s,d,a,kap,beta)
    base = triangle(k,ts)
    K = L-2*t/k-beta/(2*k)
    Cv = M*m*m/(2*k)+K*m/2
    Cxi = F+K*m/2
    C0 = base+c+cost
    t0,r = R(theta),R(rho)
    assert 0 < r < t0/2 and r < R(".3") and Cxi > 0 and K > 0 and C0 > 0 and Cv > 0
    C = borell(k,theta)
    h = r*(1-r/t0)
    x = 1-r*r/(t0*t0)-h*Cxi/F
    assert x > 0
    A = (h*C0+r*r*(C/t0-A3))/x
    if odd:
        t0 = R('.82')
        C = borell_odd(k,'.82')
        cap = 1-1/R(k)-F-A2-reference(k)[7]
        h = r*(1-r*r)
        x = 1-r*r/(t0*t0)-r**3-h*Cxi/F
        assert cap > 0 and x > 0
        A = (h*C0+r*r*C+r**3*cap)/x
    B = h*Cv/x
    init = r*borell(k,'.6')/(1-r/R('.6'))
    if trace:
        print('aux:',k,*[v.str(6)for v in (L,cost,c,base,C0,Cv,Cxi,C)])
    return A,B,init

if __name__=='__main__':
    for k in range(5,16):
        for r in ['.006','.008','.010','.015','.020','.025','.030']:
            out = result(k,r,trace=(r=='.006'))
            print(k,r,*[v.str(7) for v in out],flush=True)
