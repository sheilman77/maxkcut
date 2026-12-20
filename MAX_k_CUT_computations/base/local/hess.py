"""Directed estimates of the simplex Hessian, using python-flint 0.9.0."""
from flint import arb as R, acb, ctx
from math import comb, factorial as fac
from functools import lru_cache
from itertools import combinations_with_replacement
from fractions import Fraction
import sys
if not __debug__:raise RuntimeError('Do not disable Python assertions')
ctx.prec=150
phi0=1/(2*R.pi()).sqrt()
sq2=R(2).sqrt()
def phi(t):return phi0*(-t*t/2).exp()
def Phi(t):return (-t/sq2).erfc()/2
def integral(f):
    z=acb.integral(lambda t,analytic:f(t),-16,16,rel_tol=R('1e-26'),abs_tol=R('1e-26')).real
    assert z.is_finite() and z.rad()<R('1e-21')
    return z+R(0,'1e-37')
def setup(k):
    n=k-1; r=R(1)/n
    mu,nu=[integral(lambda t:k*phi(t)*Phi(t)**n*t**d) for d in [1,2]]
    sigma=(1-r*r).sqrt()
    q=(1-(1-4*r*r).sqrt())/(2*r)
    b=(1-2*q*r).sqrt()/sigma
    P=((1-q*q).sqrt()/sigma)**n*sigma*b**(-(n-1))*q/r
    C=(nu-1)*k*r/((k-2)*sigma*mu*b)
    assert 0<C<R('.31') and 0<r<q<R('.27')
    return mu,nu,q,P,C
def moments(k,C):
    @lru_cache(None)
    def I(a,j):
        assert 0<=a<=6 and 2<=j<=k
        return integral(lambda t:t**a*phi(t)**j*Phi(t)**(k-j)*(C*t-C*C/(2*k)).exp())
    return I
def first(k,q,P,A,I):
    beta=(R(2)*(k-2)/k).sqrt()
    i0=I(0,2)
    i1=beta*(I(1,2)+I(0,3))
    ix=I(0,2)-I(1,3)-I(0,4)
    i2=beta*beta*(I(2,2)+2*I(1,3)+I(0,4)+ix/(k-2))
    off=A*(k-1)*ix
    diag=A*k/2*(i2-i1*i1/(i0+q/(A*k)))
    assert off>0 and diag>0
    return off,diag
def poly(j):
    return {j-2*i:(-1)**i*fac(j)//(2**i*fac(i)*fac(j-2*i)) for i in range(j//2+1)}
def product(a,b):
    c={}
    for (u,s),v in a.items():
        for (t,q),w in b.items():
            c[u+t,s+q]=c.get((u+t,s+q),0)+v*w
    return c
def H(j):return {(u,0):v for u,v in poly(j).items()}
def trunc(a,b):
    # Conditional integral of He_a He_b up to t as polynomial in t and lambda(t)=phi(t)/Phi(t), times Phi(t).
    c={}
    for i in range(min(a,b)+1):
        w=comb(a,i)*comb(b,i)*fac(i)
        j=a+b-2*i
        if j==0:c[0,0]=w
        else:
            for u,v in poly(j-1).items():
                c[u,1]=c.get((u,1),0)-v*w
    return c
def third(k,I):
    @lru_cache(None)
    def entry(x,y,rest):
        V=product(product(H(x[0]),H(x[1])),product(H(y[0]),H(y[1])))
        for i,j in rest:V=product(V,trunc(i,j))
        denom=fac(x[0])*fac(x[1])*fac(y[0])*fac(y[1])
        for i,j in rest:denom*=fac(i)*fac(j)
        return sum(v*I(a,2+b) for (a,b),v in V.items())/R(denom).sqrt()
    def cell(a,b):
        p=list(tuple(sorted(t)) for t in zip(a,b))
        return sum(entry(*sorted((p[0],p[j])),tuple(sorted(p[1:j]+p[j+1:]))) for j in range(1,k))
    B=[tuple(x.count(i) for i in range(k)) for x in combinations_with_replacement(range(k),3)]
    L=R('.34')
    G=[[(L if x==y else R(0))-cell(x,y) for y in B] for x in B]
    for p in range(len(B)):
        assert G[p][p]>0
        for i in range(p+1,len(B)):
            f=G[i][p]/G[p][p]
            for j in range(p+1,len(B)):G[i][j]-=f*G[p][j]
    return L
def traces(C):
    # Upper bounds up to degree 5
    out=[R(0) for i in range(6)]
    for j in range(8000):
        l=R(j)/500;u=R(j+1)/500
        x=l.union(u)
        w=phi(l)*(C*u).exp()
        a,b=R(1),x
        H=R(1)
        for i in range(1,6):
            H+=abs(b)**2/fac(i)
            out[i]=out[i].max(w*H)
            a,b=b,x*b-i*a
    assert 100*R(16)**10*phi(R(16))*(16*C).exp()<R('1e-20')
    return [f.max(R('1e-20')) for f in out]
def check(k):
    n=k-1;r=R(1)/n
    mu,nu,q,P,C=setup(k)
    A=n*P/mu
    I=moments(k,C)
    off,diag=first(k,q,P,A,I)
    group=next(i for i in [5,6,7,8,9,10,12,15,20,30,40,50] if k<=i)
    if not k in known:
        a=traces(C)
        for u in range(k,group+1):known[u]=(C,a)
    Cup,a=known[k]
    if Cup is not C:assert C<Cup
    L3=third(k,I) if k<=7 else a[3]
    z=R('.8')
    majorant=phi0/(1-z*z).sqrt()*(C*C*(1+z)/(2*(1-z))).exp()/(1-(q/z)**2)
    odd=2*A*(q**2*L3+q**4*a[5]+q**6/z**7*majorant)
    even=2*A*r*(q*a[2]+q**3*a[4]+q**5/z**6*majorant)
    aux=2*A*r*r*a[1]+r*r*odd
    total=(off.max(diag)+odd).max(even).max(aux).max(r*r*even+A*r**3/q*k*I(0,2))
    print(k,*[round(float(x),7) for x in [off,diag,odd,even,aux,total]],flush=True)
    assert total<R('.94')
    d=(q*r-r*r)/(2*(1-2*q*r))
    l=C*C/2; m=n-1
    G=(l/2).exp()*(m*(m+2)*(m+4)+3*(m+2)*(m+4)*l+3*(m+4)*l*l+l**3)
    assert A*d*d*k*G*phi0/sq2<R('.005')
    assert mu>1 and q/r<R('1.1')
known={}
if __name__=='__main__':
    for k in range(5,51):check(k)
