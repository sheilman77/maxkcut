"""Fourteen coefficientwise rank-two comparisons, including the zero quadratic weight."""
from bparams import *
import time
def angular(l,r,u,w,M,delta):
    # E_theta[(c+A*cos(theta)-B*cos(2*theta))_+]
    c=-M*r/arb(2).sqrt()-u-w*(r*r/2-1)
    A=l*r;B=delta*l*r*r
    if A==0:return c.max(arb(0))
    assert A>0
    if B==0:
        lo=(-c/A).max(arb(-1)).min(arb(1))
        hi=arb(1)
    else:
        assert B>0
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
    ctx.prec=192
    start=time.monotonic()
    h=a('.01');n=800;z=[a(Q(i,100)) for i in range(n+1)]
    A=[(-r*r/2).exp() for r in z]
    J=[(r/arb(2).sqrt()).erf()*(pi/2).sqrt()-r*e for r,e in zip(z,A)]
    p=[arb(0) for i in z]
    for j in range(n):
        mass=A[j]-A[j+1];mr=J[j+1]-J[j]
        p[j]+=(z[j+1]*mass-mr)/h
        p[j+1]+=(mr-z[j]*mass)/h
    assert all(x>0 for x in p) and (sum(p)+A[n]).contains(1)
    tail=(z[n]**2+2)*A[n]
    for k in range(1,N+1):
        B,b,c=params_at(k)
        t2=a(B[2]*R)
        delta=a('.27')*t2
        M=a('.2801')-a('.0843')*t2
        g=a(aa)/(1-4*a(aa)*a('.27')**2*t2)
        assert a('.24')<M<a('.29') and g>0 and 1/(2*pi).sqrt()+delta<a('.5')
        vmax=arb(0)
        for j in range(51):
            l=a(Q(j,100));u=(a('.53')+a('.57')*t2)*(l-M);w=a('.96')*t2*(l-M)
            assert abs(u)<a('.20') and abs(w)<a('.082') and delta*l+abs(w)/2<a('.087')
            v=sum(zp*angular(l,r,u,w,M,delta) for zp,r in zip(p,z))
            v+=tail+a('.087')*h*h/4
            penalty=u*u/b+a('.96')**2*t2*(l-M)**2
            Y=2*v+(M*pi.sqrt()/2+u)/2+g*penalty-l*l
            vmax=vmax.max(Y)
        gap=c-a(aa)*a('.156')**2-4*g*(vmax+h*h/4)
        assert gap>a('.0004'),(k,gap)
        if k==1:assert gap>a('.009')
        print('Rank two',k,'w2',t2.str(6),'max nodal',vmax.str(10),'gap',gap.str(10),'seconds',round(time.monotonic()-start,3),flush=True)
if __name__=='__main__':verify()
