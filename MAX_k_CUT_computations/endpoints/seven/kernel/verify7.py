"""Verify the axial dual and radial bounds. Use python-flint 0.9.0."""
from s import *
from orientcheck import *
from rverify import integrate_joint
def borell(k):
  assert 5<=k<=17
  n=k-1
  t=R('.9')
  u=R(1)/k
  p=(2*u-1).erfinv()*sqrt2
  h=acb.integral(lambda v,a:(-p*p/(1+v.sin())).exp(),-t.asin(),t.asin(),rel_tol=R('1e-24'),abs_tol=R('1e-24')).real/(4*R.pi())
  e=((1-t)/(1+t)).sqrt()
  hp=Q(-e*p)-Q(-p/e)
  K=k*(hp-k*h)
  assert hp+K*(1-2*u)>0 and 0<K<10
  gamma=1-1/(t*t*n*n)
  return t,k*h,K,gamma

import json
if not __debug__:raise RuntimeError("Enable assertions")
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def moment(x):
   v=phi(x)
   return (Q(x),v,x*v,(x*x-1)*v)
def integrate(x,y,a,d=0):
   # polynomial in He_0,...,He_3
   m=(x+y)/2
   u=R(m.mid(),((y-x)/2+R('1e-27')).upper())
   assert u.contains(x) and u.contains(y)
   v=a[0]+u*a[1]+(u*u-1)*a[2]+u*(u*u-3)*a[3]
   if v<=0:return 0
   if v>=0:return dot(a,moment(x))-dot(a,moment(y))
   if d>=20:return v.max(0).upper()*(y-x)
   return integrate(x,m,a,d+1)+integrate(m,y,a,d+1)
def witness(k,pf,μ,m):
  t,cp,cl,α,a0,a1,h,a2,sh=(R(pf[j])for j in ['t','cp','cl','alpha','a0','a1','h','a2','sh'])
  n=k-1
  a=cp*n**3;b=cl*n**2;c=α*(a*b).sqrt()
  K0,K1,K2,K3,K4,K5=map(R,pf['K'])
  g=1-1/(R('.9')**2*n**2)
  Cdual=arb_mat([[a+6*K0,-c+6*K1,3*sqrt2*K2],[-c+6*K1,b+6*K3,3*sqrt2*K4],[3*sqrt2*K2,3*sqrt2*K4,3*n/g+3*K5]])
  assert Cdual.det()>0
  inv=Cdual.inv()
  H=m[3]-3*m[1]-sh
  M=[R(1),m[1],m[2]-1]
  assert a>0 and b>0 and 0<α<1 and a1>=0 and a0>0 and h>0 and a2>0
  assert R(k)*sqrt6+abs(H)<95
  tau=R(pf["tau"]);vk=R(pf["shift"])/n
  assert 0<tau<1 and vk>0
  def endpoint(s,z):
   w0,w1,w2,lam=z
   assert lam>=0
   penalty=sum(z[i]*inv[i,j]*z[j] for i in range(3) for j in range(3))
   if s==0:
      assert all(i==0 for i in z)
      return R(0)
   assert all(abs(i)<10000 for i in z) and abs(s)<100 and h<5
   a0a=(-2*w0,-2*w1,-2*w2,2*s)
   a0b=(-2*w0-6*k*a1,-2*w1+6*k*a0,-2*w2-6*k*a1,2*s)
   a0c=(-2*w0-6*k*a2*(1+h*h),-2*w1+12*k*a2*h,-2*w2-6*k*a2,2*s)
   I=integrate_joint(pf["h"],[a0b,a0a,a0c],s,lam,tau,n,140 if abs(s)<R("1.3") else 25)
   Veff=(1-m[2]-tau*(2*m[1]-m[3]))/R(2*(n-1)).sqrt()
   penalty+=2*lam*Veff+vk*lam**2/6
   return k*(I+R("1e-21"))+2*dot(M,z)+penalty-2*s*H-s*s
  points=sorted((R(s),list(map(R,z)))for s,z in pf['witness'].items())
  assert points[0][0]<=-95 and points[-1][0]>=95
  Q1=R(0);L=None
  for s,z in points:
    q=endpoint(s,z)
    if L is not None:
      assert s>L
      Q1=Q1.max(q.max(q0)+(s-L)**2/4)
    L=s;q0=q
  return Q1.upper(),H,t,cp,cl,α,a0,a1,h,a2,sh
from math import comb
from pathlib import Path
from curve import curve
def pd(K):
    for m in range(1,len(K)+1):
        assert arb_mat([[K[i][j] for i in range(m)] for j in range(m)]).det()>0
def mv(K,x):return [dot(r,x) for r in K]
def vector(x):return [R(1),x,(x*x-1)/sqrt2]
def poly(c,x):return sum(v*x**i for i,v in enumerate(c))
def grad(c,x):return sum(i*v*x**(i-1) for i,v in enumerate(c) if i>0)
def trans(c,x):return [sum(comb(j,i)*c[j]*x**(j-i) for j in range(i,len(c))) for i in range(len(c))]
def enclose(c,d,u,a0,a1,a2,h,hh,L,extra,step,ang,R0,R1,k,row,shift,low,lt,tight):
    vs,ls=row[:2]
    vs=[R(v)/1000 for v in vs];ls=[R(v)/1000 for v in ls]
    dlt=[(v-w,t) for v,w,t in zip(vs[1:],vs,ls)]
    sk=R(k).sqrt();sp=(R(k-1)/k).sqrt()
    def avg(y):return vs[0]*sp*y+sum(v*((sp*y-t)*Q(sk*(t-sp*y))+phi(sk*(t-sp*y))/sk) for v,t in dlt)
    def slope(y):return sp*(vs[0]+sum(v*Q(sk*(t-sp*y)) for v,t in dlt))
    val0=avg(R(0))
    sall=sp*max(vs)
    assert max(ls)<5 and min(ls)>-5 and k>=5
    tailr=sp*(vs[-1]+sum(abs(v)*Q(sk*(10*sp-t)) for v,t in dlt))
    taill=sp*vs[0];tail0=sum(v.max(0)*(-t*Q(sk*t)+phi(sk*t)/sk) for v,t in dlt)
    # 2 hKT = c Q + d phi. u are ascending powers, quartic tangent at hh on the right
    def airy(y):return poly(c,y)*Q(y)+poly(d,y)*phi(y)
    def deriv(y):return grad(c,y)*Q(y)+(grad(d,y)-poly(c,y)-y*poly(d,y))*phi(y)
    def grad1(y):
       q=grad(u[:4],y)+4*u[4]*y.min(hh)**3
       return q+deriv(y)+2*a2*(y-h).max(0)
    def grad0(y):return grad(u,y)+deriv(y)-a0+2*(a1+extra)*y
    def sec0(y):return (airy(R(0))-airy(y))/y-poly(u[1:],y)+a0-(a1+extra)*y
    # Bound negative secants by interval arithmetic. -L is a lower derivative bound on positive half-line.
    test=R(0)
    for i in range(-13*step,10*step):
       def check(y):
         v= -grad1(y) if i>=0 else (-grad0(y) if 20*i>=-step else sec0(y))
         if i<0:v+=R0+((avg(y)-val0)/y).min(sall) if 20*i< -step else R0+slope(R(R(0)).union(y))
         else:v+=R1.max(R0-2*extra*y).max(ang)+slope(y)
         if i>=0 and not y>low:v+=lt
         if i in shift:v-=dot(vector(y),shift[i])/y
         return v.upper()
       v=check(R(R(2*i+1)/(2*step),R(1)/(2*step)))
       if tight and v>R("10.295"):
          fac=16
          v=max(check(R(R(2*j+1)/(2*step*fac),R(1)/(2*step*fac))) for j in range(i*fac,(i+1)*fac))
       test=test.max(v)
    assert 0<h<hh<9 and u[4]<0 and all(abs(i)<1000 for i in c+d)
    # For y>=10, omitted normal terms in derivative below 10^-10.
    L=L.max(test)
    pc=[L-R0-tailr+u[1]+4*u[4]*hh**3-2*a2*h-R('1e-10'),2*u[2]+2*a2,3*u[3]]
    assert all(x>0 for x in trans(pc,R(10)))
    # y=-t, t>=10. use Q(-t)=1 up to absolute polynomial-weighted error.
    pc=[airy(R(0))-c[0]-R('1e-10')-tail0,L-R0-taill+u[1]+c[1]-a0,-u[2]-c[2]-a1-extra,u[3],-u[4]]
    assert all(x>0 for x in trans(pc,R(13))),trans(pc,R(13))
    return L.max(test)
def profile(k,pf,step=256,verbose=False,raw=False):
    n,mu,F,m,p,f,A2,A3,c,lam,r,d,tail,Lt=scores(k)
    qstar,H,t,cp,cl,α,a0,a1,h,a2,sh=witness(k,pf,mu,m)
    θ,Hodd,Ko,g=borell(k)
    q=lambda key:R(pf[key])
    zeta=q('zeta');u0=q('u0');gamma=q('gamma');vax=q('vax')
    A,B,C,D,E,G=map(R,pf['K'])
    K=[[A,B,C],[B,D,E],[C,E,G]]
    def sub(x,y,z):return [[A-x,B,C],[B,D-y,E],[C,E,G-z]]
    assert u0>0
    pd(sub(u0,0,0));pd(sub(1,-1/(n*g),0));pd(sub(-n/g,1,-1/(n*g)))
    pd([[D+n/g,E],[E,G-1]])
    if q('shift')>0:
        tau=q('tau');vk=q('shift')/n;uk=R('2.15')*vk
        assert 0<tau<1
        pd([[A+n/g,B,C,1],[B,D-1,E,-tau],[C,E,G+1/(n*g),0],[1,-tau,0,vk]])
        pd([[D+n/g,E,sqrt2],[E,G-1,-2*tau],[sqrt2,-2*tau,uk]])
    pa=A-sqrt2*C+G/2;pb=B-E/sqrt2;pc=C/sqrt2-G/2
    pd([[pa,pb/2,pb/2,zeta],[pb/2,pc,D/2-zeta,E/(2*sqrt2)],[pb/2,D/2-zeta,pc,E/(2*sqrt2)],[zeta,E/(2*sqrt2),E/(2*sqrt2),G/2]])
    M=[R(1),m[1],(m[2]-1)/sqrt2]
    r2=R(2*(n-1)).sqrt();r4=R(8*(n*n-1)).sqrt()
    V=[(1-m[2])/r2,(2*m[1]-m[3])/r2,(4*m[2]-1-m[4])/(sqrt2*r2)]
    Q4=(m[4]-2*m[2]-1)/r4
    R4=(m[4]-6*m[2]+3)
    Cb=sub(0,1,-1/(n*g))
    W=mv(K,M);Z=mv(Cb,V)
    z=[2*i/(k*r2) for i in Z];w=[2*i/k for i in W]
    qa=2*(u0+1/(n*g))*Q4/(k*r4);qb=2*vax*R4/(24*k*n*g)
    Dax=H/(3*k)
    a=z[1];b=2*qa-z[2]/sqrt2
    assert 0 < (m[3]-2*m[1])/(m[2]-1) < R("1.48")
    assert a>0 and b>0 and gamma>1 and a*(gamma-1)*n>b*4*n*R(n).sqrt()/(3*R(3).sqrt()) and a*(gamma-1)*n>a
    U=[-w[0]+w[2]/sqrt2-z[0]+z[2]/sqrt2+qa-3*qb,
       -w[1]-z[1]-3*Dax,
       -w[2]/sqrt2+z[0]-sqrt2*z[2]-lam/g-2*qa+6*qb,
       z[1]+Dax,z[2]/sqrt2-qa-qb]
    hh=R('4.5')
    cc=[2*A-sqrt2*C,2*B,sqrt2*C]
    dd=[2*B-sqrt2*E,2*D+sqrt2*C-G,2*sqrt2*E,G]
    shift=reorder(pf,K,step)
    low=R(pf["low"])/1000;lt=q("lt")
    assert low>0 and lt>0
    L0=enclose(cc,dd,U,a0,a1,a2,h,hh,q('L'),b*(gamma-1)*n,step,a,a*(gamma-1)*n,b*4*n*R(n).sqrt()/(3*R(3).sqrt()),k,pf['curve'],shift,low,lt,pf.get('tight',False))
    L=L0
    def momenttail(j):return R(2)**(R(j)/2)*(gamma*n/2).gamma_upper(R(n+j)/2)/(R(n)/2).gamma()
    tailrad=2*a*(momenttail(3)-gamma*n*momenttail(1))+b*(momenttail(4)-gamma*n*momenttail(2))
    if pf.get('radial',False):
        def T(j):return momenttail(j+2)-gamma*n*momenttail(j)
        meanradius=sqrt2*(R(n+1)/2).gamma()/(R(n)/2).gamma()
        tailrad=a*m[1]*T(1)/meanradius+b*m[2]*T(2)/n+a*a*T(0)/(4*b)
    tail4=-U[4]*k*((hh**3+3*hh)*phi(hh)+(3-hh**4)*Q(hh)-4*hh**3*(phi(hh)-hh*Q(hh)))
    Ttau=a2*k*((1+h*h)*Q(h)-h*phi(h))
    ref=(1-q('ratio')-R(1)/k)*n**3+n*n*F-n*A2
    base=dot(p,cc)+dot(f,dd)-(dot(W,M)+dot(Z,V))/k
    base-=(u0+1/(n*g))*Q4**2/k+(2*vax-vax*vax)*R4**2/(24*k*n*g)
    base+=k*d*d+(qstar-sh**2)/(6*k)
    base+=ref/g+(Hodd-θ*F)/(g*θ**5*n*n)
    base+=Ttau+tailrad+tail4+lt*stopcost(k,pf["low"])
    A0=1+1/(θ**2*n*n)
    e=L*m[1]/(2*n*mu**2)
    A=A0-e;B=((1-Ko/(θ**5*n**5))/g-cp/6)*n*n/(k*k)
    C=e+cl/6;D=α*(cl*cp).sqrt()*n/(6*k);E=base/F
    row=pf['curve']
    if pf.get('integration_variable')=='y':
        from curveY import curve as enclose_curve
    else:
        enclose_curve=curve
    Qcost,charge=enclose_curve(k,*row)
    xs,pr=R(row[2])/1000,R(row[3])/1000
    C-=(xs*mu-Qcost)/(n*mu**2)
    D-=xs*pr/(2*n*mu*R(k).sqrt())
    E+=charge/F
    assert all(x>0 for x in [A,B,E])
    if verbose:print(k,*[round(float(i),7) for i in (L0,L,A,B,C,D,E,C/A,A/E,qstar,base)],flush=True)
    def rounded(x):
        st=str(round(float(x),12))
        assert abs(R(st)-x)<R('1e-12')
        return st
    if raw:return [k,A,B,C,D,E]
    return [k]+[rounded(v) for v in (A,B,C,D,E)]
if __name__=='__main__':
    for path in sys.argv[1:]:
        pf=json.load(open(path))
        profile(pf['k'],pf,verbose=True)
