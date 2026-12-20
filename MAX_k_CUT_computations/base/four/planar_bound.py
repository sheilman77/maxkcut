"""Directed scalar bound for the rank-two projection; only python-flint is needed."""
from flint import ctx, arb
from fractions import Fraction as Q
import time
def a(x):
    z=Q(x);return arb(z.numerator)/z.denominator
ctx.prec=192
pi=arb.pi()
M=a('.253');delta=a('.09');gamma=a('.953')
s2=arb(2).sqrt()
def angular(l,r,u,w):
    # E_theta[(c+A*cos(theta)-B*cos(2*theta))_+]
    c=-M*r/s2-u-w*(r*r/2-1)
    A=l*r;B=delta*l*r*r
    if A==0:return c.max(arb(0))
    assert A>0 and B>0
    disc=A*A+8*B*(c+B)
    if disc<=0:return arb(0)
    assert disc>0
    s=disc.sqrt()
    lo=((A-s)/(4*B)).max(arb(-1)).min(arb(1))
    hi=((A+s)/(4*B)).max(arb(-1)).min(arb(1))
    if hi<=lo:return arb(0)
    assert hi>lo and -1<=lo and hi<=1
    return (c*(lo.acos()-hi.acos())+A*((1-lo*lo).sqrt()-(1-hi*hi).sqrt())-B*(lo*(1-lo*lo).sqrt()-hi*(1-hi*hi).sqrt()))/pi
def verify():
    t=time.monotonic()
    assert a('.872')/(1-12*a('.872')*delta**2)<gamma
    assert 1/(2*pi).sqrt()+delta<a('.5')
    h=a('.01');n=800;z=[a(Q(i,100)) for i in range(n+1)]
    # Exact weights for piecewise-linear interpolation against the Rayleigh density.
    A=[(-r*r/2).exp() for r in z]
    J=[(r/s2).erf()*(pi/2).sqrt()-r*e for r,e in zip(z,A)]
    p=[arb(0) for i in z]
    for j in range(n):
        mass=A[j]-A[j+1];mr=J[j+1]-J[j]
        p[j]+=(z[j+1]*mass-mr)/h
        p[j+1]+=(mr-z[j]*mass)/h
    assert all(x>0 for x in p)
    assert (sum(p)+A[n]).contains(1)
    # At r>=8 the positive part is <= r^2.
    tail=(z[n]**2+2)*A[n]
    vmax=arb(0);worst=-1
    for j in range(51):
        lam=a(Q(j,100));u=a('.74')*(lam-M);w=a('.32')*(lam-M)
        assert abs(u)<a('.19') and abs(w)<a('.082')
        assert delta*lam+abs(w)/2<a('.087')
        v=sum(zp*angular(lam,r,u,w) for zp,r in zip(p,z))
        v+=tail+a('.087')*h*h/4
        Y=2*v+(M*pi.sqrt()/2+u)/2+gamma*(u*u/a('2.97')+3*w*w)-lam*lam
        assert Y<a('.06432'),(j,Y)
        if Y>vmax:vmax=Y;worst=j
    budget=a('.06432')+h*h/4
    assert a('.26666')-a('.872')*a('.156')**2-4*gamma*budget>0
    print('All 51 price nodes and 800 radial panels passed. Largest nodal bound',vmax,'at j =',worst)
    print('Uniform one-cell bound',budget,'normalized gap at .156',a('.26666')-a('.872')*a('.156')**2-4*gamma*budget,'seconds',time.monotonic()-t)
if __name__=='__main__':verify()
