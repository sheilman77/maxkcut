"""Uniform quadratic cost for balanced positive-correlation comparison."""
from cubic import *
from fractions import Fraction as Q
if not __debug__:raise RuntimeError("Use assertions")
@lru_cache(None)
def family():
 return coeffs()
@lru_cache(None)
def priced(k,r0):
 r=a(str(r0));n=k-1;m=k-2
 assert 5<=k<=15 and 0<r<=a(1)/n and r<=a('.12')
 alpha,gg=tail.moments(k)
 s=(a(k)/n).sqrt();theta=r*r/(1-r*r)
 la=gg*(n-1)/(2*n*s)*(theta*m*k).sqrt()
 assert la<a('.1') and theta<a(1)/15
 K=alpha*s;T=a('4.35');F=a('.4')
 d=a('.167');b=a('.0112');w=a('.019')
 assert d*d<4*b and b+w-d*d>0 and d*d*(b-w)**2<4*(b+w-d*d)*b*w
 # Lower bound the line weight by its exponential tangent.
 fac=a('.95')
 while True:
    M=fac*a('.737');U=M/30-theta/2;Y=1-M*a('1.305')
    if U>0 and Y>0 and 4*U*Y>(la+M*a('.0993'))**2:break
    fac-=a('.002')
 assert fac>a('.68')
 Q2=np.full((7,4,4),R(0),dtype=object)
 for j,ss in enumerate([R(1),-d,b]):Q2[j:j+5]+=family()*(ss/fac)
 G=Gram(k-1,True,6)
 top=R(0)
 for ix,g,D in G.matrices(G.radial(0,1,0,theta=theta))[1:]:
    M=np.sum(Q2[:,ix[:,None],ix[None,:]].transpose(1,2,0)*g,axis=-1)
    lim=a(math.ceil(np.linalg.eigvalsh(np.array(M,dtype=float))[-1]*1e5+0.01))/10**5
    cholesky(np.eye(len(M),dtype=int)*lim-M)
    top=top.max(lim)
 J=lambda m:(1-theta)**(-a(m+6)/2)*(1+theta*a(6*m).sqrt()/2)**2
 D=lambda x:1+x*x+(x*x-1)**2/2
 fn=lambda x:D(x)*tail.phi(x)*(theta*x*x/2-la*x).exp()
 fp=lambda x:D(x)*tail.phi(x)*(theta*x*x/2).exp()
 eps=a('1e-35')
 A=direct(lambda x:fp(x)/(x-T),a('4.75'),18)+direct(lambda x:fn(x)/(-x),-18,-6)+eps
 B=direct(lambda x:fn(x)/(T-x),-18,0)+direct(lambda x:fp(x)/(T-x),0,T-F)+direct(fp,T-F,18)/F+eps
 M=4*tail.phi(T-F)*(D(T+F)*D(T-F)).sqrt()*(theta*(T+F)**2/2).exp()
 h=(a(m)/k).sqrt()
 C=n*J(m-1)*(direct(fp,T/h,18)+eps)
 C2=(top+A*J(m)+(B+M)*C)/K
 v=a('.82')
 p=1/(1+v);q=v*p+theta;assert p>q
 L=tail.phi(a(0))/(1-v**2).sqrt()*(la*la/(2*(p-q))).exp()
 A=(1+v*v)/(4*(1-v*v))-theta/4
 B=v/(1-v*v)
 assert A>B/2
 S=(2*(1-v*v)*(A+(A*A-B*B/4).sqrt()))**(-a(m)/2)
 Cs=4*L*S/K
 assert Cs>v*v*C2
 cost=r*(1-r/v)*C2+r*r*Cs/v**3
 assert cost<1
 return C2,Cs,cost
if __name__=='__main__':
 for s in sys.argv[1:]:
  k,r=s.split(':')
  print(k,r,*map(float,priced(int(k),Q(r))),flush=True)
