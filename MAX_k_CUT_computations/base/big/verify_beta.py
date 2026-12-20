"""Directed verification of separated diagonal width. Requires python-flint."""
from flint import arb as A,ctx,acb
from bisect import bisect_right
ctx.prec=128
if not __debug__: raise RuntimeError('Enable assertion checks.')
norm=1/(2*A.pi()).sqrt()
rt2=A(2).sqrt()
def Q(x):return (x/rt2).erfc()/2
def phi(x):return norm*(-x*x/2).exp()
def box(a,b):return A(a).union(A(b))
def moments(k):
    val=acb.integral(lambda x,ana:k*x*phi(x)*Q(-x)**(k-1),-14,14,abs_tol=A('1e-23'),rel_tol=A('1e-23')).real
    assert val.is_finite() and val.rad()<A('1e-12')
    return val+A(0,2*k*phi(A(14)))
def data(x):
    P=Q(-x); q=phi(x)/P; y=x+q; D=y*q
    assert 0<D<1
    return y,P.log()+q*q/2,q,D/(1-D)
def lookup(mesh=2000):
    yp=[]; tab=[]
    for j in range(-12*mesh,15*mesh+1):
        v=data(A(j)/mesh)
        yp.append(float(v[0]));tab.append(v)
    def f(a):
        j=bisect_right(yp,float(a.lower()))-1
        while j>=0 and not tab[j][0]<=a:j-=1
        if j<0:raise ValueError(a)
        return j,tab[j]
    return f
def rem(l0,b):
    i,(x,u,q,B)=l0
    j,(y,v,_,_)=tab(b)
    if i==j:return B/2
    return (u+q*(y-x)-v)/((y-x)*(y-x))
def active(k1,k2,mesh=300,amt='1.91'):
    assert 51<=k1<=k2<=91
    jobs=list(range(k1,k2+1))
    mus=[moments(k) for k in jobs]
    assert all(2<mu<3 for mu in mus)
    lambdas=[1-1/A(k) for k in jobs]
    lam=box(lambdas[0],lambdas[-1])
    a=A(amt)
    x0=A(0)
    T=A(10)
    nodes=[]
    for j in range(0,10*mesh):
        x=A(j)/mesh
        z=A(j+1)/mesh
        L=data(x)[0]
        v=box(L,data(z)[0])
        P=Q(-z)
        nodes.append((v,tab(L),[P**k/mesh for k in jobs]))
    bounds=[A(1000)]*len(jobs)
    edges=list(range(660,720,1))+list(range(720,850,2))+list(range(850,1341,5))
    for jr,hr in zip(edges,edges[1:]):
        l=A(jr)/1000;u=A(hr)/1000
        sig=lambda r,p:(1+p*(r*r-1)).sqrt()
        ratio=lambda r,p:(r+1)/(1+sig(r,p))
        R=box(ratio(l,lam),ratio(u,lam))
        s=box(sig(l,lam),sig(u,lam))
        assert data(x0)[0]*(2+s)/(2*(1+s))<a/(1+u)
        assert s>A('.65') and s<A('1.35')
        assert 0<a<A('2.14')
        assert (T+lam*a*box(l-1,u-1))/s>A('7.9')
        w=[A(0)]*len(jobs)
        for V,LV,weights in nodes:
            delta=lam/s*(a-R*V)
            y=V+box(l-1,u-1)*delta
            M=delta*delta*rem(LV,y)
            w=[m+u*M for m,u in zip(w,weights)]
        for i,(k,mu,p) in enumerate(zip(jobs,mus,lambdas)):
            R=box(ratio(l,p),ratio(u,p))
            s=box(sig(l,p),sig(u,p))
            main=p*R**2+2*p*R/s*(R-p*a/mu)
            lower=main-A('1e-17')-2*k/mu*w[i]
            assert lower.is_finite()
            bounds[i]=bounds[i].min(lower)
        if jr==660:
            print(jr,'current',min(float(w.lower()) for w in bounds),flush=True)
    print('final',amt,k1,k2, [round(float(w.lower()),7) for w in bounds],flush=True)
    return bounds

if __name__=='__main__':
    z=A('7.9')
    cost=(1/A(2)**51*(1/(51*phi(A(0)))+A('2.14')+1)
          +91*A('1.35')*phi(z)/(z*z)+91*(2*Q(A(10))+phi(A(10))))
    assert cost<A('3e-14')
    assert 91*6*(phi(A(10))+Q(A(10)))<A('1e-17')
    tab=lookup()
    for k1,k2,m,t in [(51,54,850,'1.90'),(55,62,550,'1.90'),(63,75,450,'1.98'),(76,91,450,'2.02')]:
        b=active(k1,k2,m,t)
        assert all(z>A('0.832') for z in b)
    print('PASS')
