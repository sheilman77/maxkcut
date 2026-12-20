from finish import *
def reweight(k,rows,data,ll,hh):
 n,mu,F,m,p,f,A2,A3,c,lam,r,d,tail,Lt=scores(k)
 A,B,C,U,E=data
 x0,a0,a1,*_=rows[0]
 assert A>0 and B>0 and C>0 and E>0 and a1>dataV(x0)
 E+=A*(2/mu*Q(-x0)**k/(k*phi(x0))+R('1e-20'))
 err=R(n)/k*a1*a1/(2*a0*mu)*Q(-x0)**k
 lo=600;hi=0;v=R(0);z2=R(0)
 for _,_,_,l,h,bet in rows:
  if h<=ll or l>=hh:continue
  best=R(0);zm=R(0)
  for step in ([10,11,12,13,14,15,16,17,18,19,20,22,24,26,28,30] if h<=95 else [10]):
   j=R(step)/10
   i0=1000+step*(l-100);i1=1000+step*(h-100)
   if i0<0:continue
   beta=bet if step==10 else min(g[-1].lower() for g in rows if g[3]*10<i1 and g[4]*10>i0)
   price=a1
   if i0<500:
    x=R(i0)/1000;y=R(i1)/1000
    price=(a0/(1-x)).union(a0/(1-y)).min(a1)
   theta=n*price/(k*mu*R(k).sqrt())
   aa=A*((beta-err)*j*j-(j-1)**2)-C
   ab=A*theta*j-U
   gp=aa-ab**2/B
   if gp>best:
    best=gp;zm=B-ab**2/aa
  assert best>0 and zm>0,(l,h,best)
  ell=R(l)/100;rr=R(h)/100
  if ell-1>(k*E/best).sqrt() or 1-rr>(k*E/best).sqrt():continue
  lo=min(lo,l);hi=max(hi,h)
  v=v.max(E/best);z2=z2.max(E/zm)
 assert lo<hi
 return lo,hi,v,z2.sqrt(),(E+(C+U**2/B)*v)/A
