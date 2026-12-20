"""Verify the five and six label global comparison at every 0 < -(k-1)rho < 1.

Run python3 verify.py with numpy and python-flint installed.
There are no saved input tables. Ordinary floating point only selects
lines, or presents the output. Each line is tested on its full panel
by concavity and outward rounded endpoint bounds.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
from collections import Counter
from math import factorial
from flint import arb as R, acb, ctx
import numpy as np
from width import A, low, phi, Phi, prices, score

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 160
SCALE = 10**11
N = 10000
COUNT = 2*N//5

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


class Comparison:
    def __init__(self,k):
        assert k in (5,6)
        ctx.prec = 160
        self.k = k
        n = self.n = k-1
        r = self.r = A(1)/n
        s = self.s = (A(k)/n).sqrt()
        self.B = A(3*n)/2
        mu = integrate(lambda x,a: k*x*phi(x)*Phi(x)**n)
        nu = integrate(lambda x,a: k*x*x*phi(x)*Phi(x)**n)
        self.F = mu**2/n
        self.v = s*mu/k
        m2 = s*s*(nu-A(1)/k)
        self.lam = n*(m2-1)/(k*(n-1))
        assert self.lam > 0
        self.A2 = n*(m2-1)**2/(2*k*(n-1))
        A3,A4,A5 = (weight(k,j) for j in range(3,6))
        assert A3 > 0 and A4 > 0 and A5 > 0
        cap = A('.5')-A(1)/k-self.A2-A4
        rest = A('.5')-self.F-A3-A5
        assert cap > 0 and rest > 0
        self.parity = r*r*cap+2*r**3*A5+4*r**5*rest
        assert phi(A(0)) < A('.4')
        self.prices = prices(k,mu)
        ctx.prec = 128
        self.gamma = A('.0124' if k == 5 else '.0096')
        c = score(k)
        assert c > self.gamma
        print('k',k,'price count',len(self.prices),
              'linear score integral',float(c),flush=True)

    def profile(self,d='1',H='.5',h='3'):
        d,H,h = map(A,(d,H,h))
        k,n,r,s = self.k,self.n,self.r,self.s
        c = r/2
        T = c*(1+r*r)*d*self.lam
        assert 0 < d <= 1 and h > H > 0 and T*H*H > c*r*r
        lower = (2*(n*s)**n*A(k).sqrt()*H**(n+2)/
                 ((2*R.pi())**(A(n)/2)*factorial(n+2)))
        upper = k*((1+h*h)*Phi(-h)-h*phi(h))
        a = 2*(self.v-T*h)
        E = (c*(self.parity+(1+r*r)*(1-d)**2*self.A2)
             +T*(lower+upper))
        e = T*d*self.lam/(2*k)
        assert a > 0 and E > 0 and e > 0
        return a,E+A('1e-16'),e

    def cells(self,a,eta,extra=0):
        """Interval minima of Psi, with optional extra quadratic subtracted."""
        assert eta > 0 and a > 0 and extra >= 0
        sigma = eta*self.s
        lines = [(eta*b,sigma*J-(sigma*p)**2/(4*self.B))
                 for b,p,J in self.prices]
        # Float argmax is only a proposal.
        w,t = np.array(lines,float).T
        X = (np.arange(COUNT)+.5)/N
        pick = np.argmax(t[:,None]+w[:,None]*X,axis=0)
        def panel(i,j):
            w,t = lines[j]
            def value(l):
                x = l-self.v
                return t+w*l-a*x-(1+extra)*x*x
            l,r = A(i)/N,A(i+1)/N
            return low(value(l).min(value(r)),SCALE)
        return [panel(i,int(j)) for i,j in enumerate(pick)]

    def lengths(self):
        rows = []
        for d,H,h,u in [
                ('.60','.61','1.85','-.02'),
                ('.85','.51','2','.02'),
                ('1','.50','2.4','-.02'),
                ('1','.50','2.7','.02')]:
            a,E,_ = self.profile(d,H,h)
            tab = self.cells(a,a+A(u))
            rows.append((tab,-low(-E,SCALE)))
        G = list(range(COUNT))
        for _ in range(4):
            for tab,cap in rows:
                minimum = min(tab[j] for j in G)
                G = [i for i in G if tab[i]+self.n*minimum <= cap]
                assert G
        bounds = {5:(2050,2950),6:(1900,2600)}
        l,u = bounds[self.k]
        print('retained length panels',min(G),max(G),flush=True)
        assert l <= min(G) and max(G) < u
        return l,u

    def zcap(self,first,last):
        """Exclude Z >= z by narrowing the lengths for this hypothesis."""
        if self.k == 5:
            z,h,tests = A('.85'),'2.8',['.25','.21','.12']
        else:
            z,h,tests = A('.425'),'3',['.19','.15']
        a,E,e = self.profile(h=h)
        Y = self.s*self.gamma*(z/self.s**4).min(A('.538')**2)
        G = list(range(first,last))
        for val in tests:
            eta = A(val)
            assert a > eta > 0
            tab = self.cells(eta,eta)
            cap = -low(-(E-e*z-(a-eta)*Y),SCALE)
            minimum = min(tab[j] for j in G)
            G = [i for i in G if tab[i]+self.n*minimum <= cap]
            print('assuming Z >=',float(z),'eta',val,'panels',
                  (min(G),max(G)) if G else 'none',flush=True)
            if not G:
                break
        assert not G
        return z

    def polar(self,pure=False):
        k,n,s,v = self.k,self.n,self.s,self.v
        if pure:
            first,last = 0,COUNT
            z = A('.30' if k == 5 else '.15')
            eta = 2*v-A('.075')
            tab = self.cells(eta,eta)
            y = s*self.gamma*(z/s**4).min(A('.538')**2)
            assert k*A(min(tab))/SCALE+A('.075')*y > A('1e-16')
            a,E,e = 2*v,A('1e-16'),A(0)
            eta = a-A('.04')
            C = A('1.30')
        else:
            first,last = self.lengths()
            z = self.zcap(first,last)
            a,E,e = self.profile(h='2.8')
            eta = A('.25' if k == 5 else '.21')
            C = A('1.15')
        rate = a-eta
        assert rate > 0
        tab = self.cells(eta,eta,C*rate)
        J = A(min(tab[first:last]))/SCALE
        ybound = (E-k*J)/rate
        print('pure' if pure else 'residual','Y intercept',float(ybound),flush=True)
        assert ybound > 0 and k*v > ybound
        W = (k*v-ybound)**2/k
        assert s*s*(v+A(last)/N+ybound/k)/(2*W) < C
        p = s*s-((n-1)*z/n).sqrt()
        q = s*s+(z/(n*(n-1))).sqrt()
        assert p > 0
        g = n*s-p.sqrt()-(n-1)*q.sqrt()
        bonus = max((s*rate*g*A(i+1)/N-A(tab[i])/SCALE).upper()
                    for i in range(first,last))
        D0 = v*ybound
        Dz = v*(E-e*z-n*J+bonus)/rate
        print('D upper at endpoints',float(D0),float(Dz),flush=True)
        # The first-moment argument uses the pure intercepts separately.
        iz = {(5, True): ('.00120','.00360'), (6, True): ('.00026','.00121'),
              (5, False):('.00484','.01012'), (6, False):('.00149','.00402')}
        u0, uz = map(A, iz[k,pure])
        assert D0 < u0 and Dz < uz
        assert D0.max(Dz) < A('.0104' if k == 5 else '.0044')

if __name__ == '__main__':
    for k in (5,6):
        C = Comparison(k)
        C.polar(pure=True)
        C.polar()
    print('Verified both cases.')
