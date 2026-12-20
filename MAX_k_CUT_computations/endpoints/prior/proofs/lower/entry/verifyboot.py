from stronger import *
import os
from fractions import Fraction
def highest(xs):return max(w.upper() for w in xs)
@cache
def getrows(k,level):
 rows=data[k][level]
 X0,a0,a1=rows[0][:3]
 alt={}
 if level==0:
  for row in open('w3.log'):
   l,j,x,g,b,i,h,w=row.split();i,h=int(i),int(h)
   if int(l)!=k:continue
   assert j=='0' and x=='.35' and g=='.97' and i>=0 and h==i+1 and h<=250
   assert R(b)<=a1 and R(b)>=a1/2
   assert i not in alt
   alt[i]=(R(b),R(w))
  assert len(alt)==250
 d=[]
 for _,_,_,l,h,beta in rows:
  if l<50 and level==0:
    pr=(a0/(1-R(l)/100)).union(a0/(1-R(h)/100)).min(a1)
    altbeta=min(alt[t][1].lower() for t in range(5*l,5*h))
    if altbeta>beta:
      beta=altbeta
      pri=[(a0/(1-R(t)/500)).union(a0/(1-R(t+1)/500)).min(alt[t][0]) for t in range(5*l,5*h)]
      pr=pri[0]
      for x in pri[1:]:pr=pr.union(x)
    assert pr>a1/2
  else:pr=a1
  d.append((l,h,beta,pr))
 return X0,a1,d

def coarse(k,level):
 n,mu,F,m,p,f,A2,A3,c,lam,r,d,ta,Lt=scores(k)
 x0,a1,rows=getrows(k,level)
 a=2*Q(-x0)**k/mu
 return a/(k*phi(x0))+R('1e-20'),a*n/k*a1 if level==0 else R(0),rows

@cache
def prep(k,level):
 if level in (4,5):
  n,mu,F,m,*_=scores(k)
  x0,a1,lo,hi,path=(R('-.5'),R('1.26'),60,140,'fine126.txt') if level==4 else (R('-.10'),R('1.04'),20,150,'c104.log')
  a=2*Q(-x0)**k/mu
  eps0=a/(k*phi(x0))+R('1e-20')
  if level==4:eps0+=a*(1+a1)
  assert dataV(x0)<a1 and a1<2
  out=[]
  for line in open(path):
   if int(line.split()[0])!=k:continue
   if level==4:
    _,b,idx,g,w=line.split()
    assert int(g)==500 and 500+int(idx)==lo*5+len(out)
   else:
    _,l,x,c,b,idx,h,w=line.split()
    assert int(h)==int(idx)+1 and x=='-.10' and int(idx)==lo*5+len(out)
   assert abs(a1-R(b))<R('1e-20')
   out.append(R(w))
  assert len(out)==5*(hi-lo)
  return eps0,R(0),[(i,i+1,min(u.lower() for u in out[(i-lo)*5:(i-lo+1)*5]),a1) for i in range(lo,hi)]
 if level!=3:return coarse(k,level)
 eps0,eps1,high=coarse(k,1)
 n,mu,F,m,*_=scores(k)
 x0,a1,_=getrows(k,1);assert abs(x0-R('.10'))<R('1e-20')
 a=2*Q(-x0)**k/mu
 out=[]
 for line in open('w5.log'):
    kk,l,x,c,b,i,h,w=line.split()
    if int(kk)!=k:continue
    i,h=int(i),int(h); assert x=='.10' and i==len(out) and h==i+1
    pr=(R(c)/(1-R(i)/500)).union(R(c)/(1-R(h)/500)).min(R(b))
    assert pr>a1/2 and pr<=a1
    out.append((R(w),pr))
 assert len(out)==250
 low=[]
 for i in range(50):
    tmp=out[i*5:i*5+5]
    p=tmp[0][1]
    for t in tmp[1:]:p=p.union(t[1])
    low.append((i,i+1,min(t[0].lower() for t in tmp),p))
 return eps0,a*n/k*a1,low+high

def advance(k,profile,ll=0,hh=600,level=0,H=None,dbg=False,stepmax=28,cut=None,step0=10):
 n,mu,F,m,p,f,A2,A3,c,lam,r,d,ta,Lt=scores(k)
 A,B,C,U,E=profile
 eps0,eps1,rows=prep(k,level)
 if level in (1,2):eps0+=2*Q(-getrows(k,level)[0])**k/mu*(getrows(k,level)[1]+1)
 E1=E+A*eps0
 assert ll>=rows[0][0] and hh<=rows[-1][1] and A>0 and B>0 and C>0 and E1>0
 lo=600;hi=0;v=R(0);z2=R(0)
 if H is not None:
  H=R(H);cost=tail(k,H)
 for l,h,beta,pr in rows:
  if h<=ll or l>=hh:continue
  ell=R(l)/100;rr=R(h)/100
  best=R(0);zm=R(0)
  for step in (range(10,stepmax+1) if level in (1,2,4) else range(step0,stepmax+1) if h<=100 else range(10,step0+1)):
   j=R(step)/10
   i0=1000+step*(l-100);i1=1000+step*(h-100)
   if i0<10*rows[0][0] or i1>10*rows[-1][1]:continue
   if step==10:bt=beta;price=pr
   else:
    valid=[u for u in rows if u[0]*10<i1 and u[1]*10>i0]
    bt=min(g[2].lower() for g in valid)
    price=valid[0][3]
    for u in valid[1:]:price=price.union(u[3])
   theta=n*price/(k*mu*R(k).sqrt())
   aa=A*((bt-eps1)*j*j-(j-1)**2)-C
   ab=A*theta*j-U
   gp=aa-ab**2/B
   if gp>best:
    best=gp;zm=B-ab**2/aa
   if H is not None and h<100:
    tau=(H-m[1]*rr).max(R(0))
    for m0 in range(1,21):
     t=R(m0)/20
     y=lam*((1-t)*tau**2+t*(m[2]+H*H-2*H*m[1]*rr-cost)-k*lam*t*t/(2*n))
     if cut and m0<20:
      top=R(cut)
      u=H*top-t*(top-H)**2/(4*(1-t))
      y=lam*t*(m[2]+u-(H+top)*m[1]*rr-k*lam*t/(2*n))
     if not y>0:continue
     z=lam*((1-t)*(2*H*tau-tau*tau)+t*(1+H*H))
     if cut and m0<20:z=lam*t*(1+u)
     z=abs(z)
     a1=aa+y/(1-ell)**2
     b1=abs(ab)+z/(2*R(k).sqrt()*(1-rr))
     gp=a1-b1**2/B
     if gp>best:
      best=gp;zm=B-b1**2/a1
  assert best>0 and zm>0,(k,l,h,best,profile)
  if dbg and l%5==0:print(k,l,float(best),float(E1/best),float((k*E1/best).sqrt()))
  if ell-1>(k*E1/best).sqrt() or 1-rr>(k*E1/best).sqrt():continue
  lo=min(lo,l);hi=max(hi,h)
  v=v.max(E1/best);z2=z2.max(E1/zm)
 assert lo<hi
 return lo,hi,v,z2.sqrt(),(E+(C+U**2/B)*v)/A
def readprofile(k,path):
 n,mu,F,*_=scores(k)
 row=next(r for r in csv.DictReader(open(path)) if int(r['k'])==k)
 tiny=R('1.1e-12')
 a,b,c,u,d=[R(row[x]) for x in 'ABCUE']
 return (a+R(0,tiny))*n*mu**2,(b-tiny)*n,(c+tiny)*n*mu**2,(u+R(0,tiny))*n*mu,(d+tiny)*F
def stages(k,debug=False):
 n,mu,F,m,*_=scores(k)
 assert k<3*m[1]*(2*R.pi()).sqrt()
 def hi(z):
  assert z<1
  return int((100*k*phi((1-2*(1+z)/k).erfinv()*sqrt2)/m[1]).upper().ceil().unique_fmpz())
 q=advance(k,base(k,'.8','2','1'),hh=300,H='1',stepmax=10,cut='2')
 print('initial',k, q[0], q[1], *map(float,q[2:]))
 assert hi(q[3])<=140
 q=advance(k,base(k,'.8','2.2','1.2'),hh=140,H='1.2',stepmax=10,cut='2.2',level=3)
 ll,hh=q[0],min(hi(q[3]),q[1])
 print('coarse',k,ll,hh,*map(float,q[2:]))
 if k==10:
  q=advance(k,base(k,'.8','2.2','1.1'),ll,hh,3,H='1.1',cut='2.2',step0=14)
  ll,hh=q[:2]
  print('startup',k,ll,hh,*map(float,q[2:]))
  for idx,lev,cap in [('seed',5,100),('rough',4,36),('bridge',4,18)]:
   assert max(100-ll,hh-100)<=cap
   pf=readprofile(k,idx+'.csv')
   q=advance(k,pf,ll,hh,lev,step0=15,stepmax=41)
   ll,hh=q[:2]
   print(idx,k,ll,hh,*map(float,q[2:]))
  assert max(100-ll,hh-100)<=17
  return q[2:]
 for idx,lev in [('seed',3),('seed',1),('seed',2),('seed',2),('nonlinear',2),('rough',2),('quad',2),('quad',2)]:
  pf=readprofile(k,idx+'.csv')
  if idx in ('rough','quad'):assert ll>= (64 if idx=='rough' else 83) and hh<= (136 if idx=='rough' else 117)
  q=advance(k,pf,ll,hh,lev)
  ll,hh=q[:2];z=q[3]
  hh=min(hh,hi(z))
  print(idx,lev,ll,hh,*map(float,q[2:]))
 return q[2:]
