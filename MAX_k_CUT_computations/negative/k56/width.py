"""Generalized five and six label width estimates from the six label proof.

Only the common linear score needs the centered Laplace correction.
All prices are univariate bounds with that correction omitted.
"""
from fractions import Fraction as Q
from math import factorial as fac, comb, prod
from functools import cache
from flint import arb, acb, ctx
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 160

def A(x):
    v = Q(x)
    return arb(v.numerator)/v.denominator

sqrt2 = arb(2).sqrt()
root = (2*arb.pi()).sqrt()
def phi(x):
    return (-x*x/2).exp()/root
def Phi(x):
    return (-x/sqrt2).erfc()/2

def up(x, scale):
    return int((x*scale).upper().ceil().unique_fmpz())
def low(x,scale):
    return -up(-x,scale)

def prices(k, mu, N=1000):
 ctx.prec=220
 U=10**8;F=10**9
 L=lambda x:phi(x)/Phi(x)
 V=lambda x:x+L(x)
 G=lambda x:Phi(x).log()+L(x)**2/2
 W=lambda x:Phi(x)**k
 x0=A('-.55')
 T0=acb.integral(lambda x,a: W(x), -14,x0, rel_tol=arb('1e-22'),abs_tol=arb('1e-22')).real+A('1e-20')
 const=-mu/k-T0/k-A('1e-9')
 step=1/arb(N)
 def panel(i):
    x=step*i;t=x+step/2;y=x+step
    w0=W(t);w1=W(y)
    L0=L(x)
    # |W''| <= k W(y) (k L(x)^2+1).
    d=k*w1*(k*L0**2+1)*step**2/24
    # Weighted mean of V between V(t) and V(t)+K step^2 by monotonicity and Taylor.
    K=(2*k*L0*w1/W(x)+3*L0*(V(y)**2+1))/24
    P=arb(0).min(G(t)+L(t)*K*step**2)
    return low(V(x),U),low(V(t),U),up(V(y),U),up(w0+d,F),-(w0-d)*P
 out=list(zip(*(panel(i) for i in range(-55*N//100,10*N))))
 vl,vm,vr,ww=map(lambda x:np.array(x,dtype=np.int64),out[:4])
 const+=sum(out[4])/N
 tbl=[(low(V(z),U),up(V(z),U),min(0,low(G(z),U))) for z in (A(Q(j,2*N)) for j in range(-24*N,58*N+1))]
 l,r,f=np.array(tbl,dtype=np.int64).T
 assert (np.diff(r)>0).all() and (np.diff(l)>0).all() and (np.diff(f)>=0).all()
 assert np.max(r)<30*U and np.min(l)>0 and abs(f).max()<4*U and np.max(np.abs(vr))<11*U
 res=[]
 for j in range(0,151,2):
  B=A(Q(j,100));sigma=(A(k-1)/k*B**2+A(1)/k).sqrt()
  for t in range(-4,5):
    if j<46 and t!=0:continue
    pi0=A(Q(13,15))*(B-1)+A(Q(t,50)) if j>=46 else A("-.525")
    if abs(pi0)>A('.53'):continue
    # round threshold intervals to integer ordinates
    lo=low(pi0,U);hi=up(pi0,U);u=up(sigma,U);d=low(sigma,U)
    assert vl.min()+lo>0 and U/3<d<=u<2*U and max(abs(lo),abs(hi))<U
    yl=(vl+lo)*U//u
    ym=(vm+lo)*U//u
    yr=((vr+hi)*U+d-1)//d
    i=np.searchsorted(r,yl,side='right')-1;g=np.searchsorted(l,yr,side='left')
    assert i.min()>=0 and g.max()<len(l) and np.all(g>i)
    assert (l[g]>=yr).all() and (r[i]<=yl).all()
    assert (r[i]<=ym).all() and (ym<=r[g]).all()
    # lower secant
    val=f[i]+(f[g]-f[i])*(ym-r[i])//(r[g]-r[i])
    assert val.max()<=0 and abs(val).max()<4*U and ww.max()<2*F
    # sum with another truncation at 1e-10
    h=(ww*val)//(F//100)
    assert max(abs(h))<10**11 and len(h)<10**6
    J=const-pi0/k+A(Q(int(h.sum()),100*U*N))
    res.append((B,pi0,A(low(J,10**12))/10**12))
 return res

def part(n,m,p=1):
    if n==m==0:yield ()
    elif m>0 and n>=m*p:
        for i in range(p,n//m+1):
            for tail in part(n-i,m-1,i):yield tail+(i,)
def pairing(deg):
    d=sum(deg)//2
    co=[1]
    for x in deg:
        c=[fac(x)//(fac(x-2*r)*2**r*fac(r))*(-1)**r for r in range(x//2+1)]
        u=[0]*(len(c)+len(co)-1)
        for i,b in enumerate(co):
            for j,v in enumerate(c):u[i+j]+=v*b
        co=u
    return sum(v*(fac(2*(d-r))//(2**(d-r)*fac(d-r))) for r,v in enumerate(co))

L=A(0);one=A(1)
def lo(x):return x.lower()
def hi(x):return x.upper()
def sup(x):return x.abs_upper()
def box(x,y):return x.union(y)
def q(x):return phi(x)/Phi(x)
def V(x):return x+q(x)
def abs0(x):return max(A(0),hi(x))
def maxrows(a,b):return tuple(max(c,d) for c,d in zip(a,b))
@cache
def parts(k,j):
    rows=[]
    for u in range(2,min(k,2*j)+1):
        for d in part(2*j,u):
            if d[0]>j or d.count(1)>2:continue
            c=pairing(d)*one/prod(fac(i) for i in d)/prod(fac(d.count(i)) for i in set(d))
            if c.is_zero():continue
            v=c/A(2**j*fac(j))*(A(fac(k-1))/fac(k-u))
            rows.append((d,c,v))
    return rows

def tabulate(x,N):
    lam=q(x)
    inc=x+lam
    p0=one;p1=inc
    M=[one,L]
    for j in range(2,N+3):
        M.append(lam*(M[-1]-p1))
        p0,p1=p1,inc*p1-(j-1)*p0
    var=one+M[2]
    grad=[M[j+1]+j*M[j-1] for j in range(1,N+1)]
    hess=[M[j+2]+(2*j+1-var)*M[j]+j*(j-1)*M[j-2] for j in range(1,N+1)]
    cap=(lam*lam).exp()*Phi(x-lam)/Phi(x)**2
    return (hi(M[2]),hi(-M[2]),hi(M[4]),hi(-M[4]),hi(lam),hi(cap),*map(sup,M[1:N+1]),*map(sup,grad),*map(sup,hess))
def costs(k,N,h,tab):
    top,big,p4,n4,lam,cap,*v=tab
    m=[one]+v[:N];g=[L]+v[N:2*N];b=[L]+v[2*N:]
    assert top<0 and big<1
    vmax=one+top
    vmin=one-big
    sq2=A(2).sqrt()
    z=h*(A('0.7')*(big**3/6)**2 + A('.5')*(m[3]**2/12)**2).sqrt()
    z+=h**2*(m[3]**2*big/16+abs0(n4)*big**2/32+big**4/32+abs0(n4*p4)/48)
    p=m[3]*big/(2*sq2)
    p+=h*(g[3]*m[3]/12+big**2*g[2]/(4*sq2)+big*m[3]*g[1]/(2*sq2))
    q=b[2]*big/4+m[3]**2/4+vmax**2*big
    for j in range(3,N+1):
        l=a=r=z0=p0=q0=L
        for d,c,w in parts(k,j):
            n=len(d);s=d.count(1)
            md=prod(m[i] for i in d[:n-s])
            G=H=O=L
            if s==0:
                if j>=5:
                    l+=w*k*md**2
                    if j<=6:
                        coeff=one
                        if n==2:coeff=one/sq2**(j-2)
                        if n==3:coeff=one/(4*sq2**(j-4))
                        if n==4:coeff=A("2/27").sqrt()/sq2**(j-5)
                        z0+=c*coeff*md
                for u,i in enumerate(d):
                    y=md/m[i]
                    G+=g[i]*y;H+=b[i]*y
                    for z1 in range(u):
                        t=d[z1]
                        O+=2*g[i]*g[t]*y/m[t]
            elif s==1:
                G=g[1]*md;H=b[1]*md
                O=sum(2*g[1]*g[i]*md/m[i] for i in d[:-1])
            else:
                O=2*g[1]**2*md
            a+=w*G**2
            r+=w*(H+O/A(k-1).sqrt())**2
            if j<=5:
                p0+=c*G
                q0+=c*(H+O)
        if j>=5:z+=h**(j-2)*(l.sqrt().min(z0) if j<=6 else l.sqrt())
        if j>=4:p+=h**(j-2)*(a.sqrt().min(p0) if j<=5 else a.sqrt())
        q+=h**(j-2)*(r.sqrt().min(q0) if j<=5 else r.sqrt())
    tail=(A(comb(2*N+2,N+1))/4**(N+1)/(1-h*h)*cap**k).sqrt()*h**(N-1)
    xx=2*lam
    z+=tail;p+=tail*(k*(1+xx*xx)).sqrt();q+=tail*k*(3+6*xx*xx+xx**4).sqrt()
    C=vmin-h*(A(k-1)/k).sqrt()*vmax**2-h*h*q
    err=C-h**4*p*p
    if not err>0:return None
    r=h*h*p/err.sqrt()
    if not r<1:return None
    charge=h*h*p*p/(2*err*(1-r))
    ratio=1/(1+h*h*big*big/4)
    return z,charge,ratio,p,C


def score(k,N=14,mesh=160):
    h = A('.538')
    total = A(0)
    for i in range(-mesh//2,3*mesh):
        a,b = A(i)/mesh,A(i+1)/mesh
        T = tabulate(a.union(b),N)
        C = costs(k,N,h,T)
        if not C:
            continue
        z,w,r,_,_ = C
        v = r*(T[0]**2/4-z)-w
        if v > 0:
            total += Phi(a)**k*v/mesh
    return total
