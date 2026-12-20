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

def advance(k,profile,ll=0,hh=600,level=0,H=None,dbg=False,stepmax=28):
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
  for step in range(10,stepmax+1) if (h<=100 or level in (1,2)) else [10]:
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
     if not y>0:continue
     z=lam*((1-t)*(2*H*tau-tau*tau)+t*(1+H*H))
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
 startup(k)
 h={15:'2.6',14:'2.45',13:'2.35',12:'2.35'}[k]
 profile=base(k,'.8',h,'1.25')
 ll,hh,v,z,xi=advance(k,profile,H='1.25',stepmax=10)
 print('initial',k,ll,hh,*map(float,[v,z,xi]))
 n,mu,F,m,*_=scores(k)
 assert z<R(".25") and k*phi((1-R("2.50")/k).erfinv()*sqrt2)<R("1.4")*m[1]
 hh=min(hh,140)
 for pf in ['low','basic']:
  profile=readprofile(k,''+pf+'.csv')
  for j in range(4):
   level=3 if j==0 and pf=="low" else 2 if ll>=66 and hh<=120 else 1 if ll>=50 and hh<=150 else 0
   lu,hu,v,z,xi=advance(k,profile,ll,hh,level,dbg=debug)
   print('step',pf,k,level,lu,hu,*map(float,[v,z,xi]))
   if ll==lu and hh==hu:break
   ll,hh=lu,hu
 return v,z,xi
