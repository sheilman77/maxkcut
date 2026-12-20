"""Projected moment tables for threshold estimates."""
import math, itertools
from functools import lru_cache
from collections import defaultdict
from fractions import Fraction as F
from math import comb,factorial
import numpy as np
from flint import arb as R,acb as C,ctx
ctx.prec=136
def a(x):
 if isinstance(x,R):return x
 y=F(str(x));return R(y.numerator)/y.denominator
def herm(i):
 return [(i-2*j,(-1)**j*factorial(i)//(2**j*factorial(j)*factorial(i-2*j))) for j in range(i//2+1)]
def poly(i):
 if i==0:return [(0,0,1)]
 return [(i-1,1,-1)]+([(p,q,c*(i-1)) for p,q,c in poly(i-2)] if i>=2 else [])
def partitions(m,cap=20):
 if m==0:yield ()
 else:
    for l in range(1,min(cap,m)+1):
      for b in partitions(m-l,l):yield (l,)+b
def groups(n,t):
 D=[]
 for j in range(t+1):
   for u in range(t-j+1):
    for v in range(t-j-u+1):
     for w in range(t-j-u-v+1):
      for p in partitions(t-j-u-v-w):
       if len(p)<=n-3:D.append((j,(u,v,w),p,t))
 return D
def orb(p,n):
 for ix in itertools.permutations(range(n),len(p)):
    if any(p[j]==p[j+1] and ix[j]>ix[j+1] for j in range(len(p)-1)):continue
    d=[0]*n
    for i,j in zip(ix,p):d[i]=j
    yield tuple(d)
@lru_cache(None)
def structure(n,b,c):
 _,t,v,_=b;_,s,u,_=c
 P=t+v+(0,)*(n-3-len(v))
 cs=defaultdict(int)
 for h in orb(u,n-3):
    Q=s+h
    z=tuple(sorted((min(i,j),max(i,j))for i,j in zip(P,Q)if i or j))
    cs[z]+=1
 return cs
@lru_cache(None)
def expand(z):
 if not z:return {(0,()):1}
 (i,j),*tail=z
 res=defaultdict(int)
 for u,r in herm(i):
    for v,s in herm(j):
     for (m,ps),w in expand(tuple(tail)).items():
        k=u+v
        res[m+k,tuple(sorted(ps+(k,)))if k else ps]+=r*s*w
 return res
class Gram:
 def __init__(self,n,rig=False,deg=4):
    self.n=n;self.rig=rig;self.deg=deg
    if rig:
        self.zero=R(0);self.one=R(1);self.sqrt=lambda x:R(x).sqrt();self.num=a
    else:
        self.zero=0.;self.one=1.;self.sqrt=np.sqrt;self.num=float
    self.s=self.sqrt(self.one*(n+1)/n)
 @lru_cache(None)
 def J(self,q,m):
    n=self.n
    if m>=1:return (((m-1)*self.J(q,m-2)if m>1 else 0)+((n-q)*self.J(q+1,m-1)if q<n else 0))/q
    if self.rig:
       p0=1/(2*R.pi()).sqrt(); rt=R(2).sqrt()
       val=C.integral(lambda x,an:p0**q*(-q*x*x/2).exp()*((-x/rt).erfc()/2)**(n-q),-15,15,rel_tol=a('1e-29'),abs_tol=a('1e-31')).real+R(0,a('1e-48'))
       assert val.is_finite()
       return val
    import scipy.special as sp
    x=np.linspace(-10,10,2001)
    return .01*np.sum((np.exp(-x*x/2)/np.sqrt(2*np.pi))**q*sp.ndtr(x)**(n-q))
 @lru_cache(None)
 def mx(self,ps,j):
    n=self.n;res=self.zero
    for i in set(ps+(0,)):
        weight=n-len(ps)if i==0 else ps.count(i)
        if weight==0:continue
        ks=list(ps)
        if i:ks.remove(i)
        w=self.zero
        for pair in itertools.product(*[poly(p)for p in ks]):
           u=j+i+sum(v[0]for v in pair)
           q=1+sum(v[1]for v in pair)
           w+=math.prod(v[2]for v in pair)*self.J(q,u)
        res+=weight*w
    return res
 @lru_cache(None)
 def mc(self,ps,j):
    n=self.n;res=self.zero
    for ixs in itertools.product(*[range(c+1)for c in ps]):
       d=sum(ixs)
       if d>j:continue
       bs=tuple(sorted(x-i for x,i in zip(ps,ixs)if x>i))
       factor=math.prod(comb(x,i)for x,i in zip(ps,ixs))*(-self.one/n)**d
       for h in range((j-d)//2+1):
          m=j-d-2*h
          res+=factor*(factorial(j)//(factorial(m)*factorial(h)*2**h))*(-self.one/n)**h*self.mx(bs,m)
    return res/self.s**j
 def radial(self,R2,ell,b,theta=0,order=6):
    N=self.n-1
    f=self.num
    if theta:
       return [(self.one/(1-f(theta)))**(f(N+l)/2) for l in range(self.deg+7)]
    if b==0:return [self.one/f(ell)]*(self.deg+7)
    base=f(ell)+(N+6)*f(b)
    bottom=base-R2*f(b)
    assert bottom>0 and f(b)>0
    arr=[]
    for l in range(self.deg+7):
       result=self.one/bottom
       for j in range(order-1,-1,-1):
          result=(1+(N+l+2*j)*f(b)*result)/base
       arr.append(result)
    return arr
 def matrices(self,rad,gamma=0,signed=0):
    n=self.n
    out=[]
    for deg in [3,2,1,0]:
       D=groups(n,deg)
       if gamma and deg>=2:D+=groups(n,deg-2)
       if signed and deg>=1:D+=groups(n,deg-1)
       def weight(d):
          t,s,p,i=d
          a=sum(1 for _ in orb(p,n-3));b=math.prod(math.factorial(j)for j in s+p)
          coef=self.num(gamma if i==deg-2 else 1)
          if signed and i==deg-1:coef=self.num(signed)
          return self.sqrt(coef*a*b)/b
       B=[weight(d)for d in D]
       g=np.zeros((len(D),len(D),self.deg+1),dtype=object if self.rig else float)
       @lru_cache(None)
       def get(z,j):
          return sum((x*self.mc(ps,j)*rad[m+j] for (m,ps),x in expand(z).items()),self.zero)
       for i,row in enumerate(D):
        for a0 in range(i+1):
          col=D[a0]
          gr=structure(n,row,col)
          norm=B[i]*B[a0]/sum(gr.values())
          for j in range(self.deg+1):
             g[i,a0,j]=g[a0,i,j]=norm*sum(v*get(z,j) for z,v in gr.items())
       out.append((np.array([d[0]for d in D]),g,D))
    return out
if __name__=='__main__':
 for n in [4,10,14]:
    G=Gram(n,False,4)
    print(n,[G.mc((),j) for j in range(4)])
    T=G.matrices(G.radial(0,1,0),.8)
    for i,(ix,m,D) in enumerate(T):
       B=m[:,:,0]*(ix[:,None]==ix[None,:])
       print(len(ix),np.round(np.linalg.eigvalsh(B)[[0,-1]],7), np.linalg.norm(B-np.diag(np.diag(B))))
