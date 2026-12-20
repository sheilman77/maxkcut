"""First-moment bounds. Run with the two directory arguments
  python3 first_moment.py path/to/negative path/to/endpoint
where negative contains k789 and k1015 and endpoint contains prior.
Uses the table intercepts in global56 at k=5,6.
"""
from pathlib import Path
import importlib.util
import sys
from flint import arb as A, acb, ctx
if not __debug__:
    raise RuntimeError('Enable assertions.')

def load(name, path, *args):
    spec = importlib.util.spec_from_file_location(name,path)
    mod = importlib.util.module_from_spec(spec)
    save = sys.argv
    try:
        sys.argv = [str(path), *[str(t) for t in args]]
        spec.loader.exec_module(mod)
    finally:
        sys.argv = save
    return mod
negative,endpoint = map(Path,sys.argv[1:])
mid = load('middle',negative/'k789'/'verify.py')
mid.check_inputs(endpoint)
big = load('interior',negative/'k1015'/'verify.py',endpoint/'prior'/'proofs')

ctx.prec = 128
SQ = A(2).sqrt()
ROOT = (2*A.pi()).sqrt()
delta = A('.0001')

def Phi(x):
    return (-x/SQ).erfc()/2
def phi(x):
    return (-x*x/2).exp()/ROOT
def lam(x):
    return phi(x)/Phi(x)
def u(x):
    h = lam(x)
    return h*(h+x)

def mass(k,B,v):
    n = k-1
    if k <= 6:
        # First branch of global56, table of polar intercepts.
        q0 = A('.00120' if k == 5 else '.00026')
        return ((delta+(q0/v+delta/A('.04'))/A('1.30'))/B).sqrt()
    if k <= 9:
        _,mu,F,m,_,A2,*_ = mid.reference(k)
        assert A2 > n*delta
        mid.initial(k)
        pr = (n*n*F,n*n*B/(k*k),A(0),n*n*delta)
        return mid.stage(k,0,1700,'x'+str(k),pr)[3]/k
    s = big.setup(k)
    a,b,c,d,L = big.profile(s,2,'2.4')
    assert a>0 and c>0 and d*s.F>n*n*delta and L.is_zero()
    return big.entry(s,0,0,600,'2.4')[3]/k

def check(k,N=500):
    n = k-1
    R = A('.135' if k==5 else '.115' if k==6 else '.10')
    q = A('.032' if k==5 else '.021' if k==6 else '.12')/(1 if k<=6 else k)
    eps = A('1e-20')
    mu = acb.integral(lambda x,a:k*x*phi(x)*Phi(x)**n, -12,12,
                      rel_tol=eps,abs_tol=eps).real+A(0,'1e-28')
    assert 2*k*phi(A(12))<A('1e-28')
    alpha = mu/n
    v = alpha/(A(k)/n).sqrt()
    assert alpha>0 and mu*alpha<A('.40')
    B = 3*A(n)/2
    cap = mass(k,B,v)
    assert cap<q<1/A(k)
    if k>=7:
        rounded = ['.01272','.00779','.00523','.01098','.00825',
                   '.00641','.00524','.00444','.00388']
        assert cap < A(rounded[k-7])
    lo = hi = A(0)
    for j in range(-8*N,8*N):
        x,y = A(j)/N,A(j+1)/N
        lo += Phi(x)**k*u(y+R)
        hi += Phi(y)**k*lam(x-R)*u(x-R)
    I = (-R*R/2).exp()*lo/N
    tail = 2*(Phi(A(-8))+Phi(R-8))
    assert R < 1 and tail < A('1e-10')
    J = hi/N+A('1e-10')
    assert I*R>q
    C = 2*k*(k-2)*(J/I)**2
    assert C < B and 1+(C+R*R/n)/(B-C)<3
    quantile = SQ*(1-2*(q+1/A(k))).erfinv()
    assert quantile>0
    dmax = 2*phi(quantile)+SQ*alpha
    coef = (1+3*k*dmax*dmax/(2*alpha**2))/2
    assert coef < 200 and 400*n<10000
    print(k,'mass upper',float(cap),'RI lower',float(I*R),
          'J/I upper',float(J/I),'C/B',float(C/B),
          'polar constant',float(coef),flush=True)
for k in range(5,16):
    check(k)
print('Verified all first-moment bounds.')
