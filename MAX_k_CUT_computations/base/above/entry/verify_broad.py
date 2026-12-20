from flint import arb as A, ctx, acb
from verify_slices import Q,phi,upper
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
    for j in range(-20*mesh,17*mesh+1):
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
def coarse(l,h,x00,a00,a10,mesh=100,step=2,near=False):
    k=box(l,h); p=1-1/k
    M=box(mu(l),mu(h))
    a0=A(a00);a1=A(a10)
    x0=A(x00)
    grid=nodes(l,h,x0,mesh)
    from decimal import Decimal
    assert Decimal(x00)*mesh==round(float(x0)*mesh)
    assert data(x0)[0]<A(4)
    regs=[(0,20,step),(20,40,step),(40,50,step),(50,65,step),(65,80,step),(80,100,step),(100,120,step),(120,150,step),(150,200,5),(200,300,10),(300,600,20)]
    if near:regs=[(80,120,step)]
    for lr,hr,dj in regs:
        result=A(10)
        for j in range(lr,hr,dj):
            r0=A(j)/100; r1=A(min(j+dj,hr))/100;r=box(r0,r1)
            eta=r-1
            sig=lambda r:(1+p*(r*r-1)).sqrt()
            ratio=lambda r:(r+1)/(1+sig(r))
            R=box(ratio(r0),ratio(r1))
            s=box(sig(r0),sig(r1))
            a=a0*(1+r) if j<50 else a1
            pr=p*a0*(r*r-1) if j<50 else p*a*eta
            assert pr+data(x0)[0]>0
            w=A(0)
            if j<50 or j>=200:
                for V,LV,weight,c,f in grid:
                    y=(V+pr)/s
                    vv=tab(y)[1][1]
                    w+=weight*vv-c*f
                main=(r+1)*(2*p*a0/M-1)/(1-r) if j<50 else (1+r-2*p*a/M)/eta
                # Closed integral of q(Vd/2-P) after scaling.
                # omitted lower piece linear correction
                sub=2/M*Q(-x0)**l*(A(2)*abs(p*(r*r-1))+abs(pr))/eta**2
                if j>=200:
                    tail=(24+pr)/s
                    w-=s*(phi(tail)-tail*Q(tail))
                bound=main+2*k/M*w/eta**2-sub
            else:
                for V,LV,weight,c,f in grid:
                    delta=p/s*(a-R*V)
                    y=V+eta*delta
                    w+=weight*delta*delta*rem(LV,y)
                main=p*R**2+2*p*R/s*(R-p*a/M)
                sub=p**2*(r+1)**2/s/(1+s)*2/M*Q(-x0)**l*(data(x0)[0]*(2+s)/(2*(1+s))).max(A(0))
                bound=main-sub-2*k/M*w
            if j<200:assert (24+pr)/s>12
            bound-=A("1e-20")
            assert bound.is_finite()
            result=result.min(bound)

        print(l,h,int(near),x00,a00,a10,lr,hr,-upper(-result,6),flush=True)
def bands(first=92,end=1000):
    l=first
    while l<=end:
        h=min(11*l//10,end)
        # Nominate integer gridpoints, all bounds checked afterwards
        from math import floor
        if l>1000:
            z=(2*A(1)/l).erfcinv()*A(2).sqrt()
            x0,a0,a1=(round(q*float(z),2) for q in (.61,.59,.99))
            yield l,h,str(x0),str(a0),str(a1)
            l=h+1
            continue
        m=float(mu(l))
        x0=round(100*(.85*m-.98))/100
        a0=floor(100*min(.561*m,float(data(A(str(x0)))[0])-.016))/100
        a1=floor(100*.86*m)/100
        yield l,h,str(x0),str(a0),str(a1)
        l=h+1
if __name__=='__main__':
    tab=lookup()
    for l,h,x0,a0,a1 in bands():
        coarse(l,h,x0,a0,a1)
        coarse(l,h,'.5',a0,a1,near=True)
    for l,h,x0,a0,a1 in bands(1001,4000000):
        coarse(l,h,x0,a0,a1)
