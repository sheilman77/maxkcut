"""Verify the axial dual and radial bounds. Use python-flint 0.9.0."""
from slice import *
def borell(k):
  assert 16<=k<=17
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
  H=m[3]-3*m[1]-sh
  M=[R(1),m[1],m[2]-1]
  assert a>0 and b>0 and 0<α<1 and a1>=0 and a0>0 and h>0 and a2>0
  assert R(k)*sqrt6+abs(H)<95
  def endpoint(s,z):
   w0,w1,w2=z
   penalty=(w0*w0*b+2*w0*w1*c+w1*w1*a)/(a*b-c*c)+w2*w2/(3*n)
   if s==0:
      assert all(i==0 for i in z)
      return R(0)
   assert all(abs(i)<10000 for i in z) and abs(s)<100 and h<12
   a0a=(-2*w0,-2*w1,-2*w2,2*s)
   a0b=(-2*w0-6*k*a1,-2*w1+6*k*a0,-2*w2-6*k*a1,2*s)
   a0c=(-2*w0-6*k*a2*(1+h*h),-2*w1+12*k*a2*h,-2*w2-6*k*a2,2*s)
   I=integrate(R(-12),R(0),a0b)+integrate(R(0),h,a0a)+integrate(h,R(12),a0c)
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
def row(k,pf,steps=150,dbg=False):
    n,mu,F,m,p,f,A2,A3,c,lam,r,d,tail,Lt=scores(k)
    qstar,H,t,cp,cl,α,a0,a1,h,a2,sh=witness(k,pf,mu,m)
    assert 16<=k<=17 and 1<t<2 and 2*t*t<n and H>0 and m[1]>t
    g=R('3.90')
    θ,Hodd,K,bore=borell(k)
    lam/=bore;Lt/=bore
    N=n
    Nu=n
    v0=2*(f[1]-t*f[0]-t*p[1]+t*t*p[0])-(m[1]-t)**2/k
    s=t
    g2=(1+s*s)*(p[2]-2*s*p[1]+s*s*p[0])+f[3]-4*s*f[2]+5*s*s*f[1]-2*s**3*f[0]
    V=(N+1)/(N+1-t*t); R0=t*N*r/(N+1)
    Hrad=g*n
    tailrad=2/Hrad.sqrt()*n*(n+2)*R(3)**(R(n)/2+2)*(-Hrad/3).exp()
    cross=2*V*t*N/(N+1)*c/(n*sqrt2)
    cross0=m[3]-2*m[1]-t*(m[2]-1)+tailrad
    cross1=Hrad-n+2+t*t/3
    J=Nu/(2*(Nu-2*s*s))
    assert 4*J>V*V
    v=m[2]-2*t*m[1]+t*t
    Q4=m[4]-2*m[2]-1
    P4=m[4]-4*m[2]+1
    αQ=2*Q4*(1+1/(n*bore))/(8*k*(n-1)*(n+1))
    αP=2*P4/(4*k*n*bore*(n-1))
    assert Q4>0 and P4>0
    B4=αQ+αP
    # Q term: Y^4-2Y²(B−n)+2Y²−1, P term: Y^4−Y²(B−n)−2Y²+1
    B2=2*(αQ-αP)
    Br=2*αQ+αP
    Tr=n*(n+2)*R(3)**(R(n)/2+2)*(-R(4*n)/3).exp()
    h4=R('4.5')
    T4=k*((h4**3+3*h4)*phi(h4)+(3-h4**4)*Q(h4)-4*h4**3*(phi(h4)-h4*Q(h4)))
    Tτ=a2*k*((1+h*h)*Q(h)-h*phi(h))
    assert Tr>0 and T4>0 and Tτ>0 and a2>lam+B2+2*J*v/k
    C=2*p[0]-1/R(k)+V*(v0+R0**2)+cross*cross0-N*r*r/(N+1)+J*(2*g2-v*v/k)
    C+=k*d*d-A3/bore+(qstar-sh**2)/(6*k)+Tτ
    C+=-(αQ*Q4+αP*P4)/2+B4*T4+Br*Tr
    C+=(tail-R('.5')/n**2+(Hodd-θ*F)/(θ**5*n**2))/bore
    D=H/(3*k)
    def grad(y,positive):
        w=Q(y);v1=phi(y)
        g1=2*(v1-t*w)-2*sq(y-t)*v1
        g2p=2*(y-t)*((1+t*t)*w+(y-2*t)*v1)-sq(sq(y-t))*v1
        v2=y.min(h4)
        τ0=2*a2*(y-h).max(0) if positive else -a0+2*(a1+3*n*Br)*y
        return -2*v1+V*g1+2*J*(g2p-2*v*(y-t)/k)+3*D*(sq(y)-1)-2*(lam+B2)*y-4*B4*v2**3+τ0
    assert 0<D<1 and 0<J<1 and 1<V<2 and 0<v<2
    # y<=-30. target positive for x=-y large
    assert (120*B4+3*D)*30 > 4*J*(1+t*t)+2*(a1+3*n*Br)-2*(lam+B2)
    L=2*V*t+4*J*t*(1+t*t)+3*D+a0+R('1e-10')
    # y>=12 
    L=L.max(2*a2*h+4*B4*h4**3-3*D*(12*12-1)+R('1e-10'))
    for i in range(-30*steps,12*steps):
        y=R(R(2*i+1)/(2*steps),R(1)/(2*steps))
        gy=grad(y,i>=0)
        assert gy.is_finite()
        L=L.max(-gy)
    L=L.upper();L+=2*V*(m[1]-t)/k+cross*cross1+Lt+Br*4*n*R(n).sqrt()/(3*R(3).sqrt())
    aA=(1-1/(θ**4*n**4))/bore
    A=aA-L*m[1]/(2*n*mu**2);B=((1-K/(θ**5*n**5))/bore-cp/6)*R(n*n)/(k*k);C1=aA-A+cl/6;U=α*(cl*cp).sqrt()*n/(6*k);E=C/F
    assert A>0 and B>0 and C1>0 and U>0 and E>0
    if dbg:print(k,*[round(float(u),6) for u in (qstar,L,A,B,C1,U,E,E/A)],flush=True)
    def up(u):
        y=R(round(float(u),12).__str__())
        assert abs(y-u)<R("1e-12"),u
        return str(round(float(u),12))
    return [k]+[up(u)for u in (A,B,C1,U,E)]
if __name__=='__main__':
    out=csv.writer(sys.stdout)
    out.writerow(['k','A','B','C','U','E'])
    out.writerow(row(16,json.load(open('ax16.json'))))
    out.writerow(row(17,json.load(open('ax17.json'))))
