"""A refined bound on the cost of negative assignments."""
from radial_profile import *
from radial_profile import radial as previous
from radial_profile import result as basic
from envelope import negative_correction

@cache
def negative_cost(k,pars):
    n,d=k-1,k-2
    ts,lo,hi,Ms,bs,kap0,ss,Ls,aa,bb,ww=pars
    t,L,a,b,s,w,kap=map(R,(ts,Ls,aa,bb,ss,ww,kap0))
    m,m2,m3,m4=moments(k)
    A=s*m+k*tail(s)-m2
    price=w*(w+s)
    up=price+k*((1-price)*(tail(w)+tail(w+s))+(w+s)*phi(w)+w*phi(w+s))-m2-s*m
    tau=(up+A-kap)/(2*k)
    lam=(kap+2*(m2-1))/(2*k)
    N=1000
    y0=R(4)/(5*k-4)
    assert 10*y0<8
    def T(y):
        f=2*((1+t*t-t*y)*tail(y)+(y-t)*phi(y))
        if y<t:f+=negative_correction(t,y)
        return f
    value=R(0)
    for i in range(10*N):
        l,u=R(i)/N,R(i+1)/N
        x,y=y0*l,y0*u
        C=T(-u)-T(y)+lam*(u*u-x*x)+tau*u*(u+s)-L*(l+x)
        C+=-8*a*l*l+2*a*u**4+2*b*t*u*u
        C+=-(4*a*x*x+2*b*x)*l*l+8*a*y*y+2*a*y**4+2*b*(y**3-t*x*x)
        D0=4*a*l*l-2*b*u-4*a*y*y-2*b*y
        D1=4*a*u*u-2*b*l-4*a*x*x-2*b*x
        value+=phi(l)*truncated(C,D0,d).max(truncated(C,D1,d)).max(0)
    return value*k/N

def result(k,rho,pars):
    n,mu,F,m,*_=reference(k)
    ts,lo,hi,Ms,bs,kap0,ss,Ls,aa,bb,ww=pars
    t,L,beta,r=map(R,(ts,Ls,bs,rho))
    A,B,I=basic(k,rho,pars)
    old=previous(k,ts,kap0,Ls,aa,bb,ss,ww,'4.2')[5]
    new=negative_cost(k,tuple(pars))
    K=L-2*t/k-beta/(2*k)
    Cxi=F+K*m/2
    h=r*(1-r*r)
    den=1-r*r/R('.82')**2-r**3-h*Cxi/F
    assert den>0
    A+=h*(new-old)/den
    assert A>0
    return A,B,I
