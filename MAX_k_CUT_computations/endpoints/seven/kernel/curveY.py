from s import *
from functools import lru_cache
from bisect import bisect_right,bisect_left
def VQ(x):
 q=phi(x)/Q(-x);V=x+q;B=q*V/(1-q*V)
 assert 0<q*V<1
 return V,q,B
@lru_cache(None)
def tab():
 m=1000
 val=[VQ(R(i)/m) for i in range(-35*m,11*m+1)]
 f=[float(v) for v,q,b in val]
 def low(x):
  j=bisect_right(f,float(x))-1
  while j>=0 and not val[j][0]<=x:j-=1
  assert j>=0,x
  return val[j][1:]
 return low
def curve(k,vs,ls,a0,pr0,cut,u,dx=5,ds=2):
 SP=1000
 a=R(a0)/SP;pr=R(pr0)/SP
 nl=len(ls)
 assert len(vs)==nl+1 and ls==sorted(set(ls)) and nl>0 and a0>0 and 0<pr0<5000
 assert min(vs)*SP>u*a0 and min(vs)>0 and max(vs)<50000
 assert 0<u<1000 and u%ds==0 and -1000<cut<0 and 0<dx<100
 assert (5000-cut)%dx==0
 def f0(x):return vs[0]*x+sum((v-w)*max(x-t,0) for v,w,t in zip(vs[1:],vs,ls))
 base=[f0(t)*SP for t in ls]
 def inv(j):
  vals=[w+j*a0*(t-pr0) for t,w in zip(ls,base)]
  slopes=[v*SP+a0*j for v in vs]
  assert min(slopes)>0
  def result(target):
   m=bisect_right(vals,target);i=min(m,nl-1)
   return (R(ls[i])+R(target-vals[i])/slopes[m])/SP
  return result
 points=list(range(-1000,5000,dx))+list(range(5000,10000,25))+[10000]
 grid=[]
 q0=VQ(R(cut)/SP)[1]
 F0=Q(-R(cut)/SP)**k
 x0=R(cut)/SP
 extra=R(max(vs))/SP*F0/(k*phi(x0))
 low=tab()
 den=(R(min(vs))*SP-u*a0)/(SP*SP)
 assert den>R('.01') and a<50 and k<=20 and pr>R(".52") and min(vs)>=1000 and a<20
 def lookup(t):
  m=bisect_right(base,t);i=min(m,nl-1)
  return (R(ls[i])+R(t-base[i])/(SP*vs[m]))/SP,m
 def endpoints(j):
  return [lookup(f0(y)*SP+j*a0*(y-pr0))for y in points]
 def Hbound(j,j1,f,g):
  t=f0(cut)*SP
  lo=min(inv(j)(t).lower(),inv(j1)(t).lower())
  hi=max(inv(j)(t).upper(),inv(j1)(t).upper())
  assert lo>R(-1)
  q0t=low(lo+q0)[0]
  lowj=bisect_left(ls,float(lo)*SP)
  while lowj>0 and not R(ls[lowj-1])/SP<lo:lowj-=1
  highj=bisect_right(ls,float(hi)*SP)
  while highj<nl and not R(ls[highj])/SP>hi:highj+=1
  dn=(R(min(vs[lowj:highj+1]))*SP+a0*min(j,j1))/(SP*SP)
  val=F0*q0t*(abs(lo-pr).max(abs(hi-pr)))**2/dn
  for (h,l),(v,l1),(w,r),(x,r1),y0,y1 in zip(f,g,f[1:],g[1:],points,points[1:]):
   tl=min(h.lower(),v.lower())
   th=max(w.upper(),x.upper())
   if th<x0:continue
   tl=tl.max(x0)
   y=R(y0)/SP;z=R(y1)/SP
   V,q,B=VQ(th)
   mass=phi(tl) if tl>0 else phi(th) if th<0 else phi(R(0))
   wt=mass*Q(-th)**(k-1)*(z-y)
   denom=R(min(vs[min(l,l1):max(r,r1)+1]))/SP
   tq,tb=low(y+q)
   val+=wt*(k*tq+tb*V)*abs(y-pr).max(abs(z-pr))**2/denom
  return (val*a*a+R('1e-6')).upper()
 out=[]
 for sign in [1,-1]:
  J=R(0);Z=R(0);f=endpoints(0)
  for i in range(0,u,ds):
   g=endpoints(sign*(i+ds));h=Hbound(sign*i,sign*(i+ds),f,g)
   J=J.max(h);Z+=J*ds*(2*u-2*i-ds)/(2*u*u)
   f=g
  out.append(k*Z)
 return max(v.upper() for v in out),extra
def run(k,vs,ls,a,pr,cut,u,dx=5,ds=2):
 Z,extra=curve(k,vs,ls,a,pr,cut,u,dx,ds)
 n,mu,F,*_=scores(k)
 a=R(a)/1000;pr=R(pr)/1000
 print(k,'Q',float(Z),'beta',float((a*mu-Z)/(n*mu**2)),'u',float(-a*pr/(2*n*mu*R(k).sqrt())),'err',float(k*extra/F),flush=True)
if __name__=='__main__':
 run(12,[1800,7400,11000,10000,8000,6000,4000,1800],[-910,550,1150,1550,2000,2500,2950],12000,1190,-280,136,dx=10,ds=4)
