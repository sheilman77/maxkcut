from verify7 import *
from rprice import integrate_joint
def check(name):
 pf=json.load(open(name+'.json'))
 k=pf['k']; n,mu,F,m,*_=scores(k)
 qstar,H,t,cp,cl,alpha,a0,a1,h,a2,sh=witness(k,pf,mu,m)
 tau=R(pf["tau"]); vk=R(pf["shift"])/n
 Veff=(1-m[2]-tau*(2*m[1]-m[3]))/R(2*(n-1)).sqrt()
 a=cp*n**3;b=cl*n**2;c=alpha*(a*b).sqrt()
 K0,K1,K2,K3,K4,K5=map(R,pf['K'])
 g=1-1/(R('.9')**2*n**2)
 D=arb_mat([[a+6*K0,-c+6*K1,3*sqrt2*K2],[-c+6*K1,b+6*K3,3*sqrt2*K4],[3*sqrt2*K2,3*sqrt2*K4,3*n/g+3*K5]])
 J=[0,2];inv=arb_mat([[D[i,j] for j in J]for i in J]).inv()
 M=[R(1),m[1],m[2]-1]
 def endpoint(s,z,fac):
    w0,w1,w2,lam=z
    assert all(abs(i)<10000 for i in z) and abs(s)<100 and 0<h<5 and lam>=0
    a0a=(-2*w0,-2*w1,-2*w2,2*s)
    a0b=(-2*w0-6*k*a1,-2*w1+6*k*a0,-2*w2-6*k*a1,2*s)
    a0c=(-2*w0-6*k*a2*(1+h*h),-2*w1+12*k*a2*h,-2*w2-6*k*a2,2*s)
    lo=R(pf["low"])/1000;lt=R(pf["lt"])
    assert 0<lo<h<5 and lt>0
    a0b=(a0b[0]-6*k*lt*lo,*a0b[1:])
    a0d=(a0a[0]-6*k*lt*lo,a0a[1]+6*k*lt,*a0a[2:])
    I=integrate_joint(pf["h"],[a0b,a0d,a0a,a0c],s,lam,tau,n,fac if abs(s)<4 else 12,pf["low"])
    cc=k*(I+R("1e-21"))+2*dot(M,z)+2*lam*Veff+vk*lam**2/6-2*s*H-s*s
    da=[-m[1]*D[j,1] for j in J];da[0]+=cost*price;zz=[z[j] for j in J]
    def prod(u,v):return sum(u[i]*v[j]*inv[i,j] for i in range(2)for j in range(2))
    return cc+prod(zz,zz),2*w1*m[1]+2*prod(zz,da),prod(da,da)-m[1]**2*D[1,1]-cost*price**2
 out=[]
 for row in json.load(open(name+'.ind')):
    l=R(row['l'])/1000;h1=R(row['h'])/1000
    assert l<h1 and (h1<0 or l>0)
    cost=R(row["cost"]);price=R(row["price"])/1000
    assert cost>=0
    inv=arb_mat([[D[i,j]+(cost if i==j==0 else 0) for j in J]for i in J]).inv()
    points=sorted((R(s),list(map(R,z)))for s,z in row['witness'].items())
    assert points[0][0]<=-95 and points[-1][0]>=95
    fac=(66 if l>0 else 44) if Path(name).name.startswith('u7') else (50 if l>0 else 36)
    vals=[endpoint(s,z,fac) for s,z in points]
    def valid(boost):
      acc=R(-1e6)
      for i,(a0_,a1_,a2_) in enumerate(vals):
        delta=R(0)
        for j in [i-1,i+1]:
          if 0<=j<len(points):delta=delta.max((points[i][0]-points[j][0])**2/4)
        A0=a0_+delta-qstar; A1=a1_; A2=a2_+boost*6*k*n*mu**2
        def val(x):return A0+x*(A1+x*A2)
        v=val(l).max(val(h1))
        if A2<0:
           pivot=(-A1/(2*A2)).max(l).min(h1)
           v=v.max(val(pivot))
        else:assert A2>=0
        acc=acc.max(v)
      return acc<0
    lo,hi=-100,3000
    while hi-lo>1:
       x=(lo+hi)//2
       if valid(R(x)/1000):lo=x
       else:hi=x
    print(name,row['l'],row['h'],lo,flush=True)
    assert valid(R(lo)/1000)
    out.append((row['l'],row['h'],lo,row['cost'],row['price']))
 return out
if __name__=='__main__':
 for name in sys.argv[1:]:
  rows=check(name)
  with open(name+'.gain','w')as f:csv.writer(f).writerows(rows)
