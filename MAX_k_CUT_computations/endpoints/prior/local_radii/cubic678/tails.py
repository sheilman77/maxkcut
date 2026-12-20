from flint import arb as T,acb,ctx
from math import prod
from functools import lru_cache
ctx.prec=160
def at(x):
 return T(str(x))
def q(x):
 return (-x/T(2).sqrt()).erfc()/2
def phi(x):
 return (-x*x/2).exp()/(2*T.pi()).sqrt()
def integral(f):
 z=acb.integral(lambda x,analytic:f(x),-16,16,rel_tol=T('1e-24'),abs_tol=T('1e-24')).real
 assert z.is_finite() and z.rad()<1e-19
 return z+T(0,'1e-40')
@lru_cache(None)
def moments(k):
 n=k-1;m=k-2;theta=T(1)/(n*n-1)
 mu,nu=[integral(lambda t:k*phi(t)*q(t)**n*t**j) for j in (1,2)]
 gam=(nu-1)*k*theta.sqrt()/(m*mu)
 alpha=mu/n
 assert 0<gam<T('.31') and alpha>T('.12') and T('.45')*T(2).sqrt()*alpha>T(1)/16
 return alpha,gam
def exterior(k):
 n=k-1;m=k-2;theta=T(1)/(n*n-1);v=T(m)/(2*k)
 alpha,g=moments(k)
 def chi(j,h,x,extra):
  y=T(1)-extra
  return T(2)**(T(h)/2)*(x*x*y/2).gamma_upper(T(j+h)/2,regularized=0)/((T(j)/2).gamma()*y**(T(j+h)/2))
 @lru_cache(None)
 def part(i,j,w,r):
  return v**(T(i)/2)*chi(1,i,w/v.sqrt(),theta+v/8)*chi(m-1,j,T(r),theta)
 # Polynomials  (1.1 + .50 |w| + .1 R)R,  2.1 (|w|+1.2),   2+.50 |w|+.30 R 
 terms=[[(0,1,'1.1'),(1,1,'.50'),(0,2,'.1')],[(1,0,'2.1'),(0,0,'2.52')],[(0,0,'2'),(1,0,'.50'),(0,1,'.30')]]
 def calc(w,r):
  return sum(at(x)*at(y)*part(i+h,j+l,w,r) for poly in terms for i,j,x in poly for h,l,y in poly)
 B=24*(4*(calc(0,8)+calc(5,0))+T('.0001')*calc(3,0))
 C0=part(0,2,0,8)+part(0,2,5,0)+part(0,2,3,0)
 C1=4*(part(2,0,0,8)+part(2,0,5,0)+part(2,0,3,0))
 return B,C0,C1
def trace(k,d):
 # normalized inverse moment at p=5
 alpha,g=moments(k);n=k-1;m=k-2
 theta=T(1)/(n*n-1);a=T('1.414214')*alpha
 f=T(1)-4*theta
 B=k*n/2*a*T('.8')*f**(-T(k)/2)*(4*g*g*m/(k*f)).exp()
 return (B*d**3)**T('.25')/(2*alpha*alpha*n)
if __name__=='__main__':
 for k in range(5,16):
  print(k,*[float(t) for t in (*moments(k),*exterior(k),trace(k,T('.001')))])
def remainder(k,sigma,eps):
 alpha,g=moments(k)
 n=k-1;m=k-2;theta=T(1)/(n*n-1);b=(T(k)/n).sqrt()
 la=g*(n-1)/(2*n*b);eta=g*b/2
 K=alpha*b*(1+theta).sqrt()
 s=at(sigma);e=at(eps)
 p=T(1)/(1+s);q=s*p+theta
 assert p>q+e
 L=phi(T(0))/(1-s*s).sqrt()*(la*la/(2*(p-q))).exp()
 A=(1+s*s)/(4*(1-s*s))-(theta+e)/4
 B=s/(1-s*s)
 assert A>B/2
 S=(eta*eta*m/(2*k*e)).exp()*(1/(2*(1-s*s)*(A+(A*A-B*B/4).sqrt())))**(T(m)/2)
 return 4*L*S/(K*n**4*s**5),1-1/(n*s)**2
