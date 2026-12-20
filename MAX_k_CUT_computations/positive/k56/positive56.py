"""Positive global comparison for five and six balanced labels.

Use python3 positive56.py path/to/envelope.py.  The companion file
is the positive second-degree proof's certificate.  With no argument
look in this directory. No saved numerical tables are needed.
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
from pathlib import Path
import sys
import numpy as np
from functools import cache
from flint import arb,ctx
from positive_width import A,phi,low,prices,centered_gain
if not __debug__:
    raise RuntimeError('Enable assertions.')
if len(sys.argv) > 1:
    path = Path(sys.argv[1]).resolve()
    assert path.is_file() and path.name == 'envelope.py'
    sys.path.insert(0,str(path.parent))
import envelope
from radial_profile import result

N = 10000
SCALE = 10**11
RHO = {5:'.052', 6:'.039'}
D_MAX = {5:'.0105', 6:'.0069'}
Z_MAX = {5:'.70', 6:'.58'}
# t, l, u, M, beta, kappa, s, L, a, b
ROWS = {
    5: [
        '.445 .719 1.76 7.285 -.189 -.202 .914 2.78 .00275 .01431',
        '.487 .741 1.857 8.71 -.135 -.176 .909 2.93 .00303 .01422',
        '.538 .787 2.09 13.95 -.099 -.126 .924 3.07 .00304 .01301',
    ],
    6: [
        '.514 .822 1.744 7.75 -.11 -.238 1.019 2.9 .00211 .01279',
        '.621 .861 1.946 10.23 -.147 -.159 1.031 3.17 .00213 .01027',
        '.684 .903 2.121 15.43 -.276 -.092 1.033 3.34 .00218 .00875',
        '.703 .916 2.203 28.79 .097 -.103 1.045 3.40 .00219 .00826',
    ]}
# Profile number, price band half-width in hundredths, multiplier shift.
EARLY = {5:[(0,0,'-.05'),(1,0,'-.03')],
         6:[(0,0,'-.05'),(1,0,'-.02'),(2,0,'.02')]}
LATE = {5:[(2,16,'-.005'),(1,16,'-.045'),(3,6,'0')],
        6:[(2,12,'-.01'),(1,12,'0'),(3,12,'-.01'),
           (1,12,'-.02'),(3,12,'.005'),(3,4,'0'),(1,0,'-.05')]}

class Check:
    def __init__(self,k):
        ctx.prec = 128
        n,mu,F,m,*_ = envelope.reference(k)
        self.v,self.s,self.F,self.k,self.n = m/k,(A(k)/n).sqrt(),F,k,n
        self.z = A(Z_MAX[k])
        epsilon = (2/A(k)-1).erfinv()*A(2).sqrt()
        self.count = (2800 if k == 5 else 2500)
        assert phi(epsilon) < A(self.count)/N
        rows = [result(k,RHO[k],par.split()) for par in ROWS[k]]
        self.moments = [(rows[0][2],A(1))]+[(a,1+b/F) for a,b,_ in rows]
        print('k',k,'rho',RHO[k],'profiles',
              [(float(i),float(j)) for i,j in self.moments],flush=True)
        self.wide = prices(k,mu)
        self.narrow = prices(k,mu,centered=True)
        ctx.prec = 128

    @cache
    def gain(self,d):
        if not d:
            return A(0)
        # The tightened rectangle estimate uses every h <= .59.
        k,n = self.k,self.n
        lo,hi = 1-A(d)/100,1+A(d)/100
        small = n*lo*lo/(1+n*lo*lo)
        loss = ((1/lo**2-1)**2).max((1/hi**2-1)**2)/n**2
        lower = small**2*(self.z-k*loss)
        assert lower > A('.59')**2
        gamma = centered_gain(k,d,mesh=(120 if k==5 else 140))
        assert gamma > 0
        print('band',d,'covariance lower',float(lower),
              'gain',float(gamma),flush=True)
        return gamma

    @cache
    def support(self,d):
        rows = self.narrow if d else self.wide
        lines = [(b,self.s*J) for j,b,price,J in rows if not d or abs(j-100)<=d]
        # Ordinary arithmetic proposes one price line per length interval.
        m,c = np.array(lines,float).T
        ell = (np.arange(self.count)+.5)/N
        idx = np.argmax(m[:,None]*ell+c[:,None],axis=0)
        return [lines[j] for j in idx]

    def tabulate(self,d,eta,a,G):
        assert eta > 0 and G > 0
        v = self.v
        def panel(j,b,c):
            def eval_at(t):
                return eta*(b*t+c)-a*(t-v)-G*(t-v)**2
            l,r = A(j)/N,A(j+1)/N
            return low(eval_at(l).min(eval_at(r)),SCALE)
        return [panel(j,*line) for j,line in enumerate(self.support(d))]

    def prune(self,I,tests):
        for q,d,u in tests:
            E,G = self.moments[q]
            eta = 2*self.v+A(u)
            table = self.tabulate(d,eta,2*self.v,G)
            cap = -low(-(E-eta*self.s*self.gain(d)),SCALE)
            smallest = min(table[i] for i in I)
            I = [i for i in I if table[i]+self.n*smallest <= cap]
            print('profile',q,d,u,'range',(min(I),max(I)) if I else 'empty',flush=True)
            if not I:
                break
        return I

    def run(self):
        k,n,s,v,z = self.k,self.n,self.s,self.v,self.z
        I = self.prune(list(range(self.count)),EARLY[k])
        assert I and not self.prune(I,LATE[k])
        E,G = self.moments[1]
        eta = A('.36' if k == 5 else '.275')
        t = 2*v-eta
        C = A('1.25')
        assert t > 0
        tab = self.tabulate(0,eta,eta,G+C*t)
        J = A(min(tab[i] for i in I))/SCALE
        U = (E-k*J)/t
        limit = A(max(I)+1)/N
        W = (k*v-U)**2/k
        assert 0 < U < k*v and s*s*(v+limit+U/k)/(2*W) < C
        p = s*s-((n-1)*z/n).sqrt()
        q = s*s+(z/(n*(n-1))).sqrt()
        assert p > 0
        g = n*s-p.sqrt()-(n-1)*q.sqrt()
        D = v*(U+s*g*limit)
        print('length upper',float(limit),'Y upper',float(U),'D upper',float(D),flush=True)
        assert D < A(D_MAX[k])

if __name__ == '__main__':
    for k in (5,6):
        Check(k).run()
    print('Verified positive global bounds for five and six labels.')
