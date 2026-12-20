import sys
from common import *
from pathlib import Path
def curve(k,q0,u,v,c0,c1,nodes=60,Amax=rat("6.13")):
    n,a,mu,nu,J2=common_cached(k)
    M=rat("5.62");U=Amax;R=2*k+39
    assert a*U<1
    y0=q0/(k*U) if u==0 else T(0)
    rho=u*u+v*v
    assert q0>rho and q0<R and (R-q0)*a*a/2<1
    def H(z,b,an):
        y=z+a*y0
        p=Phi(y).log(analytic=an)
        d=a*lam(y)
        D=(Phi(z-a*U).log(analytic=an)-p+(U+y0)*d)/(U+y0)**2
        A=p-y0*d+D*y0**2
        if u!=0:
            prod=Phi(z+a*u)*Phi(z+a*v)*Phi(z)**(k-2)
            return prod*(-(u+v)*d+D*(q0-rho)).exp()*(1+D*(b-q0))
        return (k*A+D*q0).exp()*(1+D*(b-q0))
    def integ(f,b,t):
        return C.integral(lambda z,an:H(z,b,an)*f(z+a*t),-3,12,
          rel_tol=T('1e-10'),abs_tol=T('1e-12')).real+T(0,rat('1e-24'))
    for b,c in [(rho,c0),(R,c1)]:
        best=T(-2)
        assert c[3]>=0 and c[2]+3*6*c[3]<0
        for j in range(nodes):
            l=-U+(M+U)*j/nodes;h=-U+(M+U)*(j+1)/nodes
            t=(l+h)/2
            f=2*n**3*((mu-J2*t)/n**2-a*integ(L,b,t))
            d=2*n**3*(a*a*integ(J,b,t)-J2/n**2)
            assert f.is_finite() and d.is_finite()
            for x in (l,h):
                diff=f+d*(x-t)-x*(c[1]+x*(c[2]+x*c[3]))-c[0]
                best=best.max(diff.upper())
        print(k,float(U),float(u),float(v),float(b),float(best),flush=True)
        assert best<0
def records(k,kind,size):
    """Check the table layout and the threshold tests used by bound.cpp."""
    rows=Path(f'{kind}{k}.txt').read_text().splitlines()
    assert len(rows)==size
    previous=T(0)
    for i,line in enumerate(rows):
        raw=line.split()
        assert len(raw)==11
        q,u,v,*co=map(rat,raw)
        assert u>=0 and v>=0
        if kind=='radius':
            # Slots 0 through 5 license the additional U=4.25 bound.
            assert v==0 and previous<u<=rat('6.13')
            assert (u<=rat('4.25'))==(i<=5)
            previous=u
        else:
            assert u*u+v*v<2*k+39-26
            if kind=='winner':
                assert u>0 and v==0
            else:
                assert kind=='fit'
                assert (u==0 and v==0) if i==0 else u>0
        yield q,u,v,co[:4],co[4:]

if __name__=='__main__':
    for k in map(int,sys.argv[1:]):
        n,a,mu,nu,J2=common_cached(k)
        assert n*(nu-1)/(n-1)<rat({9:'1.785849',8:'1.632791'}[k])
        for q,U,v,c0,c1 in records(k,'radius',8):
            curve(k,q,T(0),v,c0,c1,Amax=U)
        for args in records(k,'winner',14):
            curve(k,*args,Amax=rat('4.25'))
        for args in records(k,'fit',10):
            curve(k,*args)
