"""Additional radial tests for the positive second degree estimate."""
from envelope import (R, Phi, phi, tail, reference, integrate, basis, slope,
                      quad, triangle, defaults, borell, borell_odd, cache)

@cache
def moments(k):
    n,mu,F,m,*_ = reference(k)
    s = (R(k)/n).sqrt()
    m2 = basis(k)[0]
    def avg(j):
        return integrate(lambda x,a:k*phi(x)*Phi(x)**n*(s*x)**j)
    return m,m2,avg(3)-3*m/n,avg(4)-6*m2/n-3/R(n*n)

def truncated(C,D,d):
    """Upper expectation of the positive part of C+D*(chi^2_d-d)."""
    if not (D>0 or D<0):
        return C.max(0)+R(2*d).sqrt()*abs(D)
    z = ((d-C/D)/2).max(0)
    E = (-z).exp()
    if d == 3:
        b = 2*z.sqrt()*E/R.pi().sqrt()
        q = z.sqrt().erfc()+b
        p = z*b
    elif d == 4:
        q = (1+z)*E
        p = z*z*E
    else:
        assert 5 <= d <= 13
        # q=Q(nu,z), p=z^nu exp(-z)/Gamma(nu).
        if d%2:
            nu = R(1)/2
            q,p = z.sqrt().erfc(),z.sqrt()*E/R.pi().sqrt()
        else:
            nu = R(1)
            q,p = E,z*E
        for _ in range((d-1)//2):
            q,p = q+p/nu,p*z/nu
            nu += 1
        assert nu == R(d)/2
    v = C*q+2*D*p
    return v if D>0 else C-v

@cache
def radial(k,ts,kap0,ls,aa,bb,ss,ww,gh='4.2',N=1500):
    assert 5 <= k <= 15
    n,d = k-1,k-2
    t,L,a,b,h = map(R,(ts,ls,aa,bb,gh))
    assert 0 < t < 2 and 0 < a < R('.005') and 0 < b < R('.02') and h>2
    m,m2,m3,m4 = moments(k)
    s = R(ss)
    D = m2-m*m
    A = s*m+k*tail(s)-m2
    kap = R(kap0)
    w = R(ww)
    assert w > 0
    cost = w*(w+s)
    up = cost + k*((1-cost)*(tail(w)+tail(w+s))+(w+s)*phi(w)+w*phi(w+s))-m2-s*m
    tau = (up+A-kap)/(2*k)
    lam = (kap+2*(m2-1))/(2*k)
    assert 0 < tau < 1 and 0 < lam < 1 and 0 < s < 2
    pos = t+2*(t*t+2/R(1).exp())*phi(R(0))+2*phi(t+1/t)
    A1 = L-pos-2*b*d
    assert A1 > 0 and A1+8*(2*lam-8*a*(d+2)+4*b*t)-256*b>0
    assert 2*lam-8*a*(d+2)+4*b*t > 0
    a1 = L-pos-8*a*h**3-6*b*h*h
    a1 += (2*lam+8*a+4*b*t)*h+4*b
    assert a1>0
    positive = k*(8*a*(h*phi(h)+tail(h))+6*b*phi(h))
    def g(x):
        z = t+1/(t+x)
        return (2*((1+t*t+t*x)*Phi(x)-(x+t)*phi(x))
                +2*(t+x)*(phi(z)-z*tail(z))
                +lam*x*x+tau*x*(x+s))
    g0 = g(R(0))
    negative = R(0)
    for i in range(10*N):
        x,y = R(i)/N,R(i+1)/N
        C = g(y)-g0-L*x-8*a*x*x+2*a*y**4+2*b*t*y*y
        D0,D1 = 4*a*x*x-2*b*y,4*a*y*y-2*b*x
        negative += phi(x)*truncated(C,D0,d).max(truncated(C,D1,d)).max(0)
    negative *= R(k)/N
    Q = 2*a*(m4-2*m2-1)-2*b*(2*m-m3+t*(m2-1))
    Q -= k*(a*a*8*d*(d+2)+b*b*2*d)
    return Q-negative-positive-R('1e-11'),s,D,A,kap,negative,positive

def result(k,rho,pars,trace=False):
    n,mu,F,m,_,A2,A3,A4,_ = reference(k)
    ts,lo,hi,Ms,bs,kap0,ss,L,aa,bb = pars[:10]
    ww = pars[10] if len(pars)>10 else ('.95' if k == 5 else '1.04')
    gh = pars[11] if len(pars)>11 else '4.2'
    assert 10 <= len(pars) <= 12
    t,l,u,M,beta = map(R,(ts,lo,hi,Ms,bs))
    J,s,_,a,kap,neg,pos = radial(k,ts,kap0,L,aa,bb,ss,ww,gh)
    p = l+u
    assert 0 < l < u and M > p*p and M > s*s
    m2 = basis(k)[0]
    d = m2-p*m+l*u+k*(u*phi(l)-l*phi(u)-(1+l*u)*(Phi(u)-Phi(l)))
    lowerr = d*d+d*kap+(p*(2*d+kap)+beta)**2/(4*(M-p*p))
    upperr = a*a-a*kap+(s*(2*a-kap)-beta)**2/(4*(M-s*s))
    c = lowerr.max(upperr)/(2*k)
    K = R(L)-2*t/k-beta/(2*k)
    Cv = M*m*m/(2*k)+K*m/2
    Cxi = F+K*m/2
    C0 = triangle(k,ts)+c-J
    t0,r = R('.82'),R(rho)
    assert 0 < r < R('.1') and Cxi > 0 and K > 0 and C0 > 0 and Cv > 0
    C = borell_odd(k,'.82')
    cap = 1-1/R(k)-F-A2-A4
    h = r*(1-r*r)
    x = 1-r*r/(t0*t0)-r**3-h*Cxi/F
    assert cap > 0 and x > 0
    A = (h*C0+r*r*C+r**3*cap)/x
    B = h*Cv/x
    init = r*borell(k,'.6')/(1-r/R('.6'))
    if trace:
        print('aux:',k,*[v.str(6)for v in (C0,Cv,Cxi,C,J,neg,pos)])
    return A,B,init
