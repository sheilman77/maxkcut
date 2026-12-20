"""Global residual comparison at 0 < -(k-1) rho < 1, for k=7,8,9.

python3 verify.py [path-to-endpoint-package]
Give the optional directory to check the saved entry and width tables
byte for byte against the endpoint calculations.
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
ROOT = Path(__file__).resolve().parent / 'data'
NAMES = {7:'seven', 8:'eight', 9:'nine'}
WIDTHS = {7:'a3', 8:'e2', 9:'y2'}
# k, lower cutoff, negative price cap, slope, first/last grid indices,
# reciprocal mesh, capped-price flag
TABLES = {
    'x7':(7,'-.05','.845','.975',0,875,500,True),
    'z7':(7,'-.55','.87','1.01',160,840,500,False),
    'x8':(8,'-.05','.838','1.02',0,1750,1000,True),
    'c108':(8,'-.60','.87','1.08',220,790,500,False),
    'x9':(9,'-.05','.838','1.05',0,1750,1000,True),
    'c115':(9,'-.65','.87','1.15',245,790,500,False),
}
def check_inputs(endpoint):
    for name,(k,*_) in TABLES.items():
        orig = endpoint / NAMES[k] / 'entry' / (name+'.log')
        assert (ROOT/orig.name).read_bytes() == orig.read_bytes()
    for k,name in WIDTHS.items():
        orig = endpoint / NAMES[k] / 'final' / 'tables' / (name+'.json')
        assert (ROOT/orig.name).read_bytes() == orig.read_bytes()
    print('Confirmed entry and width inputs.')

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

def initial(k):
    n,mu,F,m,_,A2,*_ = reference(k)
    t = R(1)/n
    u = R(1)/k
    p = (2*u-1).erfinv()*SQ2
    ep = R('1e-23')
    J = acb.integral(lambda y,a:(-p*p/(1+y.sin())).exp(),
                     -t.asin(),t.asin(),rel_tol=ep,abs_tol=ep).real
    H0 = J*k/(4*R.pi())
    eta = ((1-t)/(1+t)).sqrt()
    hp = Phi(eta*p)-Phi(p/eta)
    K0 = k*(hp-H0)
    cap = R('.5')-u-A2
    assert cap > 0 and H0 > t*F and hp+K0*(1-2*u)>0 and 0<K0<1
    z = ((R('1e-16')+H0-F/n+(A2+cap/n**2)/n**2)*k*k/(1-K0)).sqrt()
    assert z < 1 and k*phi((1-2*(1+z)/k).erfinv()*SQ2) < R('1.70')*m

@cache
def lower_tail(k,H):
    L = 2000
    dh = R(H)/L
    f = [R(1)]*(L+1)
    for j in range(2,k+1):
        s = (R(k*(k-1))/(j*(j-1))).sqrt()*dh
        z = R(0)
        for i in range(1,L+1):
            z += s*j*phi((i-1)*s)*f[i]
            f[i] = z.min(1)
    return sum(f[i]*(2*(L-i)+1) for i in range(1,L+1))*dh**2

@cache
def profile(k,h,H='.4'):
    n,mu,F,m,lam,A2,A3,A4,A5 = reference(k)
    assert R(h)>R(H)>0 and lam*R(H)**2 > R(1)/n
    cap = R('.5')-1/R(k)-A2-A4
    assert cap > 0
    tail = cap/n+2*A5/n**2+4*(R('.5')-F-A3-A5)/n**4
    h = R(h)
    T = k*((1+h*h)*Phi(-h)-h*phi(h))+lower_tail(k,H)
    beta = R(1)+R(1)/n**2
    C = beta*lam*h*m/2
    E = (beta*lam*T+tail)/2+R('1e-16')
    return n*n*F-C,R(3*n**3)/(2*k*k),C,E

def load_table(k,table,ll,hh,flex):
    n,mu,*_ = reference(k)
    kl,xs,a0s,a1s,low,high,tick,small = TABLES[table]
    assert kl == k and tick in (500,1000) and ll < 1000 < hh
    x0,a0,a1 = map(R,(xs,a0s,a1s))
    assert a1 > x0+phi(x0)/Phi(x0) and a1 < 2*a0
    be = {}
    for j,line in enumerate((ROOT/(table+'.log')).read_text().splitlines(),low):
        K,level,xx,cap,a,i,h,bt = line.split()
        assert int(K)==k and level=='0' and (xx,cap,a)==(xs,a0s,a1s)
        assert int(i)==j and int(h)==j+1 and j<high
        price = a1
        if small and j*2 < tick:
            price = price.min(a0/(1-R(j).union(R(j+1))/tick))
            assert price > a1/2
        for t in range(j*1000//tick,(j+1)*1000//tick):
            be[t] = R(bt),price
    assert len(be) == (high-low)*1000//tick
    e = 2*Phi(x0)**k/mu
    ep = e/(k*phi(x0))+R('1e-20')
    if flex:
        assert not small
        ep += e*n/k*a1*R(flex)/20*min(hh-1000,1000-ll)/1000
    return be,ep,(e*n/k*a1 if small else R(0))

def stage(k,ll,hh,table,pf,j0=20,flex=0,charge=None):
    n,mu,F,m,*_ = reference(k)
    A,B,C,E = pf
    assert j0 > 0 and flex >= 0
    be,ep,e1 = load_table(k,table,ll,hh,flex)
    emin,emax = min(be),max(be)+1
    E += A*ep
    assert A > 0 and B > 0 and E > 0
    data = []
    for i in range(ll,hh):
        target = R(0)
        for st in (range(j0,81) if i<1000 else range(10,j0+flex+1)):
            j = R(st)/20
            il = 1000+(i-1000)*st//20
            ih = 1000-((999-i)*st//20)
            if il < emin or ih > emax:
                continue
            bt,pr = be[il]
            for x in range(il+1,ih):
                bt = bt.min(be[x][0])
                pr = pr.union(be[x][1])
            a = A*((bt-e1)*j*j-(j-1)**2)-C
            b = A*n*pr*j/(k*mu*R(k).sqrt())
            val = (a-b*b/B).lower()
            if val > target:
                target,ax,bx = val,a,b
        assert target > 0,(i,table)
        me = B-bx*bx/ax
        assert me > 0
        data.append((i,target,ax,bx,me))
    B0 = B+min(row[-1].lower() for row in data)/n
    lo,hi,V,Z = 10000,0,R(0),R(0)
    for i,target,ax,bx,me in data:
        t = ax-bx*bx/B0
        assert t > 0
        l,r = R(i-1000)/1000,R(i-999)/1000
        g = (t*l*l).min(t*r*r)
        if charge:
            y0,y1,y2 = charge
            b = y2+bx*y1/(B0*R(k).sqrt())
            q = y0+y2-y1*y1/(4*k*B0)
            g = g.max(g+q+(b*l).min(b*r))
        if g > E*k:
            continue
        lo,hi = min(lo,i),max(hi,i+1)
        Z = Z.max(E/me)
        V = V.max(E/target)
    z = Z.sqrt()
    if z < 1:
        h = 1000*k*phi((1-2*(1+z)/k).erfinv()*SQ2)/m
        hi = min(hi,int(h.upper().ceil().unique_fmpz()))
    assert lo < 1000 < hi
    xi = (E+C*V)/A
    print(table,lo,hi,'z,v,xi:',z.str(8),V.str(8),xi.str(8))
    return lo,hi,V,z,xi

STEPS = {
    7:[('z7',24,2,'2.8',897,1123),('z7',30,8,'3.2',898,1101),('z7',40,8,'3.2',898,1089)],
    8:[('x8',20,0,'2.2',839,1148),('c108',23,4,'3.0',921,1109),('c108',30,8,'3.2',922,1082),('c108',40,8,'3.2',922,1072)],
    9:[('x9',20,0,'2.7',901,1125),('c115',30,8,'3.1',934,1071),('c115',40,8,'3.2',935,1063)]
}
BOUNDS = { # v, z, |xi|, e
    7:('.00153','.05354','.00255','.186'),
    8:('.00078','.04490','.00146','.144'),
    9:('.00048','.03954','.00097','.120'),
}
def entry(k):
    initial(k)
    n,mu,F,m,lam,*_ = reference(k)
    ll,hh = 0,1700
    if k == 7:
        A,B,C,E = pf = profile(k,'1.8','.8')
        a = (R('.8')**2-1/(n*lam)).sqrt()
        charge = (lam*a*a/2,lam*a*a/2,-lam*a*m)
        l0,h0,*_ = stage(k,ll,hh,'x7',(A+C,B,R(0),R('1e-16')))
        l1,h1,*_ = stage(k,ll,hh,'x7',pf,charge=charge)
        assert l0 >= 873 and h0 <= 1142 and l1 >= 698 and h1 <= 1181
        ll,hh = 688,1190
    for table,j0,flex,h,low,high in STEPS[k]:
        ll,hh,V,z,xi = stage(k,ll,hh,table,profile(k,h),j0,flex)
        assert ll >= low and hh <= high
        ll,hh = low,high
    v0,z0,l0,e0 = map(R,BOUNDS[k])
    e = (k*V).sqrt()*(1+R(hh)/1000)*n/(k*(1-xi))
    assert V < v0 < l0 and z < z0 and xi < l0 < 1 and e < e0
    print('e:',e.str(8))

WIDTH_TESTS = {
    7:('.70',[('.65','.29'),('.83','.22')],'.00213','.059'),
    8:('.50',[('.87','.16'),('.99','.135')],'.00104','.041'),
    9:('.46',[('.99','.115')],'.000715','.0341')
}
def width(k):
    n,mu,F,m,lam2,*_ = reference(k)
    v,z,lam,e = map(R,BOUNDS[k])
    A,B,C,E = profile(k,'3.2')
    a,b,c,d = A/(n*n*F),B/n,C/(n*n*F),E/F
    p,r = R(n)/k,R(k)/(k-2)
    Z = z*n/mu
    price = R('.05')
    U = (SQ2*price*r*lam2*(n-1)/(n*mu)+price**2/2).exp()
    assert p*U*z < price*mu
    row = json.loads((ROOT/(WIDTHS[k]+'.json')).read_text())
    h,d0,b0 = map(R,row['parameters'][:3])
    K,G = [R(row['coeffs'][str(k)][q]) for q in ('K','D')]
    assert h*h+d0*d0 < 1 and K > 0 and b0 > 0 and G*p*p > r*K/k
    x,tests,Dmax,Nmax = WIDTH_TESTS[k]
    x = R(x)
    assert 0 < h < x and h*e <= x*d0
    J = a*(1+R(0,lam))
    d1 = d+c*n*n*v
    slope = h*K-p*U*Z**2/(h*k)
    assert J > 0 and slope > 0 and J*(slope*x-2*b0*p*e*Z) > d1
    T = x*x
    for ts,Tnext in tests:
        t = R(ts)
        assert 0 < t < 1 and t*t*T <= h*h and t*e <= d0
        beta = t*(G*p*p-r*K/k)
        ell = 2*b0*p
        eps = (1-t)*U*p/(t*k)
        assert b > J*eps
        assert J*beta*k-(J*ell)**2/(4*(b-J*eps)) > 0
        T = R(Tnext)
        assert J*t*K*T > d1
    y = (T*(n-1)/n).sqrt()
    assert y < 1
    Rmin = ((1-y).sqrt()+(n-1)*(1+y/(n-1)).sqrt())/n
    D = F*(1-Rmin*(1-lam).sqrt())
    N = (F*(1+lam)*(1-Rmin*Rmin)).sqrt()
    assert D < R(Dmax) and N < R(Nmax)
    print('verified',k,'T <',Tnext,'D <',Dmax,'N <',Nmax)
    print('D,N:',D.str(9),N.str(9))

if __name__ == '__main__':
    if len(sys.argv)>1:
        assert len(sys.argv)==2
        check_inputs(Path(sys.argv[1]))
    for k in range(7,10):
        entry(k)
        width(k)
