from finish import *
data=get("all.log")
from functools import cache
@cache
def odds(k,s):
 n=k-1
 t=R(s)
 u=R(1)/k
 p=(2*u-1).erfinv()*sqrt2
 h=acb.integral(lambda v,a:(-p*p/(1+v.sin())).exp(),-t.asin(),t.asin(),rel_tol=R('1e-24'),abs_tol=R('1e-24')).real/(4*R.pi())
 e=((1-t)/(1+t)).sqrt()
 hp=Q(-e*p)-Q(-p/e)
 K=k*(hp-k*h)
 assert hp+K*(1-2*u)>0 and 0<K<10
 return t,k*h,K
@cache
def stop(k,H):
 H=R(H);a=(R(k)/(k-1)).sqrt()
 return acb.integral(lambda z,_:k*phi(z)*Q(-z)**(k-1)*(H-a*z)**2,-14,H/a,rel_tol=R('1e-22'),abs_tol=R('1e-22')).real+R(0,'1e-27')
def tail(k,h):return k*((1+h*h)*Q(h)-h*phi(h))
def base(k,t='.84',h='2.4',H='1.35',rt='1'):
 n,mu,F,m,p,f,A2,A3,c,lam,r,d,ta,Lt=scores(k)
 th,ho,K=odds(k,t);a=R(rt);h=R(h)
 E=(ho-th*F)/th**3-A3+(R('.5')-1/R(k)-A2)/n+a*lam*(tail(k,h)+stop(k,H))+n*(1-a)**2*A2
 A=n*mu**2-F/th**2-a*lam*m[1]*h
 B=(R(n)**3-K/th**3)/k**2
 C=a*lam*m[1]*h
 return A,B,C,R(0),E
