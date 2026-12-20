from flint import arb as R
from verify_slices import Q,phi,upper,sqrt2,sqrt6
import csv
def parse():
 rows={}
 for path in ['dwide.log','dnear.log']:
  for line in open(path):
   a,b,c,d,_,f,*_=line.split()
   for k in range(int(a),int(b)+1):
    rows.setdefault((k,path=='dnear.log'),{})[int(c)]=(int(d),R(f))
 for k in range(51,92):
  for narrow in (False,True):
   init,end=(80,120) if narrow else (0,1600)
   for l,(h,beta) in sorted(rows[k,narrow].items()):
    assert l==init and l<h and beta>0
    init=h
   assert init==end
 return rows
def tiny(x):return round(float(x),6)
def calc(r,k,diaglog,dbg=True):
 mu=r['mu']+R(0,'1e-12');F=r['F']+R(0,'1e-12');n=k-1
 m=mu*(R(k)/n).sqrt()
 b0=R(n**3)/k**2
 A3=r['A3']+R(0,'1e-12')
 A2=r['A2']+R(0,'1e-12')
 d2=(r['m2']+R(0,'1e-12')-1)*n*n/(k*(n-1))
 h=R('3.1')
 a0=R('1.147') if k<63 else R('1.2')
 if dbg:print('Case',k)
 lo,hi=0,1600;delta=None
 for i in range(4):
  if i==0:
   C=R('.5')-F-A3+(R('.5')-1/R(k)-A2)/n+R('.5')/n**2
   C+=d2*k*((1+h*h)*Q(h)-h*phi(h))
   L=2*h*d2
   a=n*mu**2-F-L*m/2;b=b0;c=L*m/2
  else:
   C=r['C']+r['tail']
   L=r['L']
   if i==1:
    # permit negative cubic signs
    tail=2*k*phi(R(5))/sqrt6
    cup=R(2)/sqrt6
    slope=R(22)/sqrt6
    mult=2*cup*R('1.12')/k+slope*delta+tail
    C+=cup**2*R('1.02')/k+mult*tail
    L+=mult*slope
   a=n*mu**2-L*m/2;b=b0-r['mass']/k**2;c=L*m/2+F*r['disp']
  near=i==3
  if near:
   a0=R(1) if k<=62 else R('1.07')
  x0=R(0) if near else (R('.78') if k<63 else R('.93'))
  ε=2/mu*Q(-x0)**k*(1/(k*phi(x0))+2*a0+1)+R('1e-10')
  assert a>0 and b>0 and c>0
  Ceff=C+a*ε
  data=[];joint=R(0)
  for l,(rr,beta) in sorted(diaglog[k,near].items()):
   if rr<=lo or l>=hi:continue
   mix=a0*min(2,1+R(rr)/100)*n/k/(mu*R(k).sqrt())
   gain=a*beta-c-a*a*mix**2/b
   assert gain>0,(i,k,l,gain)
   vmax=Ceff/gain
   zmax=Ceff/(b-a*a*mix**2/(a*beta-c))
   maxdist=(k*vmax).sqrt()
   if 100-100*maxdist>rr or 100+100*maxdist<l:continue
   if rr<=100:joint=joint.max(Ceff*(m*m*k/(a*beta-c)+R("1.76")**2/b))
   data.append((l,rr,vmax,zmax,gain))
  assert data
  lo=data[0][0];hi=data[-1][1]
  v=R(0); vneg=R(0); z2=R(0)
  for l,rr,v0,z0,_ in data:
   v=v.max(v0);z2=z2.max(z0)
   if rr<=100:vneg=vneg.max(v0)
  xip=(C+c*v)/a
  delta=m*(xip+v)/2
  if dbg:print(i,tiny(C),lo,hi,'maxdist',tiny((k*v).sqrt()),'z',tiny(z2.sqrt()),'Δ',tiny(delta),'ξ',tiny(xip),'ratio',tiny((1-(k*v).sqrt())*m/(1+z2.sqrt())))
  if i==0:assert z2<R('.12')**2,(i,k,z2)
  if i==1:assert z2<R('.12')**2 and R(".88")/k>R(".0096"),(i,k,z2)
  if i==1:
   assert (1-(k*vneg).sqrt())*m>=R("1.76") and m-joint.sqrt()>=R("1.76") and m>=R("1.76")*(1+z2.sqrt()),(i,k,v,z2,joint)
  if i==2:assert k*v<R('.04'),(i,k,v)
 return dict(k=k,gap=upper(Ceff/(n**3),15),v=upper(v,10),z=upper(z2.sqrt(),8),xi=upper(xip,10),delta=upper(delta,10),a=tiny(a),b=tiny(b),c=tiny(c))
if __name__=='__main__':
 logs=parse()
 rows=[{a:R(b) for a,b in e.items()} for e in csv.DictReader(open('slices.csv'))]
 import sys
 for k in range(51,92):
  assert rows[k-51]['k']==k
  result=calc(rows[k-51],k,logs,False)
  if k==51:
   writer=csv.DictWriter(sys.stdout,fieldnames=result.keys());writer.writeheader()
  writer.writerow(result)
