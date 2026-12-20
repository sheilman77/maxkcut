from flint import arb as A, ctx, acb
from slice import Q,phi,upper
ctx.prec=128
def mu(k):
    return acb.integral(lambda z,analytic:k*phi(z)*Q(-z)**(k-1)*z,-14,14,
                        rel_tol=A('1e-23'),abs_tol=A('1e-23')).real+A(0,'1e-27')
def box(a,b):return A(a).union(A(b))
def data(x):
    P=Q(-x); q=phi(x)/P; y=x+q; D=y*q
    assert 0<D<1
    return y,P.log()+q*q/2,q,D/(1-D)
def lookup(mesh=500):
    from bisect import bisect_right
    yp=[]; vals=[]
    for j in range(-50*mesh,17*mesh+1):
        v=data(A(j)/mesh)
        yp.append(float(v[0]));vals.append(v)
    def f(a):
        j=bisect_right(yp,float(a.lower()))-1
        while j>=0 and not vals[j][0]<=a:j-=1
        if j<0:raise ValueError(a)
        return j,vals[j]
    return f
def rem(l0,b):
    i,(x,u,q,B)=l0
    j,(y,v,_,_)=tab(b)
    if i==j:return B/2
    return (u+q*(y-x)-v)/((y-x)*(y-x))
def nodes(l,h,x0,mesh=100,prec=24):
    result=[]
    nx=round(float(x0)*mesh)
    assert abs(A(nx)/mesh-x0)<A('1e-10')
    x0=A(nx)/mesh
    xs=list(range(nx,5*mesh))
    xs+=list(range(5*mesh,prec*mesh,mesh//10))+[prec*mesh]
    for i,j in zip(xs,xs[1:]):
        z=A(j)/mesh; x=A(i)/mesh
        L,C,q,_=data(x)
        V,c,*_=data(z)
        B=Q(-z)**l*(z-x)
        result.append((box(L,V),tab(L),B,c,Q(-x)**h*(z-x)))
    return result

from functools import lru_cache
mu=lru_cache(None)(mu)
def coarse(k,level,x00,a00,a10,mesh=120,step=1,lo=0,hi=600):
    p=1-1/A(k)
    M=mu(k);a0=A(a00);a1=A(a10)
    x0=A(x00)
    grid=nodes(k,k,x0,mesh)
    from decimal import Decimal
    assert Decimal(x00)*mesh==round(float(x0)*mesh)
    V0=data(x0)[0]
    assert V0<A(2) and M>1 and a0>0 and a1>0 and a1<3
    assert lo==0 and hi==250 and step==1
    for j in range(250):
            end=j+1
            r0=A(j)/500; r1=A(end)/500;r=box(r0,r1)
            eta=r-1
            sig=lambda r:(1+p*(r*r-1)).sqrt()
            ratio=lambda r:(r+1)/(1+sig(r))
            R=box(ratio(r0),ratio(r1))
            s=box(sig(r0),sig(r1))
            if j<250:
                pr=(-p*a0).max(p*a1*eta)
                a=a1.min(a0/(1-r));assert a>=a1/2
            else:
                a=a1
                pr=p*a1*eta
            assert pr+V0>0,(k,j)
            w=A(0)
            if j<125:
                for V,LV,weight,c,f in grid:
                    y=(V+pr)/s
                    w+=weight*tab(y)[1][1]-c*f
                main=(1+r-2*p*a/M)/eta
                sub=2/M*Q(-x0)**k*(V0/2*abs(p*(r*r-1))+abs(pr))/eta**2
                bound=main+2*k/M*w/eta**2-sub
            else:
                for V,LV,weight,c,f in grid:
                    delta=p/s*(a-R*V)
                    y=(V+pr)/s
                    w+=weight*delta*delta*rem(LV,y)
                main=p*R**2+2*p*R/s*(R-p*a/M)
                sub=p**2*(r+1)**2/s/(1+s)*2/M*Q(-x0)**k*(V0*(2+s)/(2*(1+s))).max(A(0))
                bound=main-sub-2*k/M*w
            if j<250:assert (24+pr)/s>12
            bound-=A("1e-20")
            assert bound.is_finite()
            print(k,level,x00,a00,a10,j,end,-upper(-bound,7),flush=True)


if __name__=='__main__':
    import sys
    tab=lookup(1400)
    level=int(sys.argv[1]);assert level in (3,5)
    for k in ([15,14,13,12] if level==3 else [12,13,14,15]):
        a=str(round(.8*float(mu(k))-.10,3))
        if level==3:coarse(k,0,'.35','.97',a,mesh=500,lo=0,hi=250)
        else:coarse(k,0,'.10','.87',a,mesh=800,lo=0,hi=250)
