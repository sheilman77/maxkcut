from flint import arb as R, acb as C,ctx
from fractions import Fraction
from functools import lru_cache
import numpy as np,sys
if not __debug__:raise RuntimeError("enable assertions")
ctx.prec=112
def A(x):
 if isinstance(x,R):return x
 y=Fraction(x);return R(y.numerator)/y.denominator
p0=1/(2*R.pi()).sqrt(); rt=R(2).sqrt()
def phi(x):return p0*(-x*x/2).exp()
def Phi(x):return (-x/rt).erfc()/2
def Q(x):return phi(x)/Phi(x)
G=7000
def look(j):
 x=R(j)/G
 q=Q(x)
 return (x+q,Phi(x).log()+q*q/2)
@lru_cache(None)
def tables():
 vals=[look(j) for j in range(-6*G,7*G)]
 return vals,np.array([float(x[0])for x in vals])
def Lambda(y):
 vals,idx=tables()
 j=int(np.searchsorted(idx,float(y)))-1
 assert 0<=j<len(vals)-1
 a,b=vals[j];c,d=vals[j+1]
 if not (a<y and y<c):
    assert j>=1 and j+2<len(vals)
    a,b=vals[j-1];c,d=vals[j+2]
    assert a<y<c
 return (b+(d-b)*(y-a)/(c-a)).min(0)
def test(k,a,b,cut,jmin,jmax,limit,mesh,cost,xcap):
 n=k-1;s=(R(k)/n).sqrt()
 a,b,cut,limit,cost,xcap=map(A,[a,b,cut,limit,cost,xcap])
 def func(z,an):
    p=Phi(z);q=Q(z)
    return p**k*(a-z)*(p.log(analytic=an)+q*q/2)
 ref=C.integral(func,cut,a,abs_tol=A('1e-20'),rel_tol=A('1e-20')).real
 mu=C.integral(lambda z,an:k*z*phi(z)*Phi(z)**n,-14,14,abs_tol=A('1e-20'),rel_tol=A('1e-20')).real+R(0,A('1e-25'))
 assert ref.is_finite() and mu>1
 def h(t):return (a-t)*Phi(t)**k
 @lru_cache(None)
 def row(i):
    x=cut+(a-cut)*i/mesh;y=cut+(a-cut)*(i+1)/mesh
    return panel(x,y)
 def panel(x,y):
    t=x.union(y);m=(x+y)/2
    q=Q(m);der=-q*(m+q)
    g=Q(t)
    credit=(-(k*Phi(t)**k*((a-t)*((k-1)*g*g-g*t)-2*g))).upper().max(0)*(y-x)**2/8
    v=h(x)+credit;w=h(y)+credit
    return x,y,m,q+der*(x-m),q+der*(y-m),(y-x)*(2*v+w)/6,(y-x)*(v+2*w)/6
 errtail=Phi(cut)**k*((a-cut)/(k*Q(cut))+1/(k*Q(cut))**2)
 beta=1/R(n).sqrt()
 xx=(xcap-s*a)/beta;eps=beta*(phi(xx)-xx*Phi(-xx))
 print('k',k,'tail',float(errtail),'smoothing loss',float(eps),flush=True)
 assert eps<cost
 gap=R(0)
 for j in range(jmin,jmax+1):
    if j==0:continue
    u=R(j)/40
    v=2*u*(a-b)+u**2
    assert a+u>b
    if j<0:
        stop=a-(-v).sqrt()
        assert stop>cut
    else:stop=a
    err=ref
    for i in range(mesh):
        t,z,m,q,r,g,l=row(i)
        if j<0 and t>stop:break
        if j<0 and not z<stop:
            assert t<stop
            t,z,m,q,r,g,l=panel(t,stop)
        if j<0:
            w=((a-m)**2+v).sqrt()
            xm=a+u-w
            d=(a-m)/w
            left=xm+d*(t-m);right=xm+d*(z-m)
        else:
            left=a+u-((a-t)**2+v).sqrt()
            right=a+u-((a-z)**2+v).sqrt()
        err-=g*Lambda(left+q)+l*Lambda(right+r)
    if j>0:
        y=a+u-v.sqrt()
        assert y<a
        def H1(t):return phi(t)-t*Phi(-t)
        def H2(t):return ((1+t*t)*Phi(-t)-t*phi(t))/2
        err+=(u+a-y)*H1(y)-H2(y)+H2(a)
    d=k*err-u*(mu-b)-limit*u*u
    gap=gap.max(d)
    print(j,float(d),flush=True)
 assert gap+errtail+limit/6400<A('.000027' if k==12 else '.000040' if k==11 else '.000046' if xcap>3.5 else '.000106')
 print(k,'debit',float(gap),'full',float(gap+errtail+limit/6400),flush=True)
if __name__=='__main__':
 test(12,'3.56','1.26','-.60',-28,28,'.167',1600,'.026','4.02')
 test(11,'3.4','1.26','-.61',-28,28,'.20',1700,'.031','3.88')
 test(10,'3.26','1.16','-.61',-28,28,'.213',1900,'.027','3.78')
 test(10,'3.04','1.16','-.61',-28,28,'.258',1900,'.121','3.23')
