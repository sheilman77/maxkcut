"""High-precision tables for the five-label transfer bound."""
import sys,os
import numpy as np
from flint import arb as A,acb,ctx
from fractions import Fraction as Q
ctx.prec=192
a=lambda x: A(str(x))
pi=A.pi();rt=A(2).sqrt();rt3=A(3).sqrt()
p0=1/(rt*pi.sqrt())
def Phi(x):return (-x/rt).erfc()/2
def phi(x):return p0*(-x*x/2).exp()
t=a('.88');r=a('.25');ht=t/(1-t*t).sqrt()
p=r*r*ht*p0/t**3
def dyad(x,k=52):
 y=float(x)
 assert abs(x-y)<a('1e-13')
 return y
def up(x,k=35):
 n=int((x*(2**k)).upper().ceil().unique_fmpz())+1
 assert abs(n)<2**53 and x<A(n)/(2**k)
 return n/2**k
def lattice(sign):
 k=5;n=4;N=7;radius=12;degree=140
 rho=t*sign;h=A(1)/N;var=1-rho**2
 q=(-2*pi**2*N**2*(1-t)/k).exp()
 alias=4*q/(1-q)**2
 s=1+t
 outside=2*s/radius*(-radius**2/(2*s)).exp()
 inside=h+(2*pi*s).sqrt()
 pre=k/(2*pi*var.sqrt())
 loss=alias+2*pre*outside*inside
 tail=A(0,(t**(degree+1)/4).upper())
 weights=[];term=A(1)
 for j in range(1,degree+1):
    term*=rho/j
    weights.append(term)
 rows=[]
 for i in range(-radius*N,radius*N+1):
    x=i*h
    col=[];c,b=A(0),phi(x)
    for j in range(degree):
        col.append(b)
        c,b=b,x*b-j*c
    rows.append((i,Phi(x),col,[q*w for q,w in zip(col,weights)]))
 total=A(0)
 for i1,(i,c,col,_) in enumerate(rows):
    for j,d,_,weighted in rows[:i1+1]:
        cdf=c*d+sum(j1*j2 for j1,j2 in zip(col,weighted))+tail
        exponent=-(i*i+j*j-2*i*j*rho)/(2*N**2*var)
        total+=(1 if i==j else 2)*exponent.exp()*cdf**n
 ans=pre*h*h*total+A(0,loss.upper())
 assert ans.is_finite()
 return ans
def constants():
 z=(A(2)/5-1).erfinv()*rt
 h=((1-t)/(1+t)).sqrt()
 H=acb.integral(lambda x,_: (-(z*z)/(1+x.sin())).exp(),-t.asin(),t.asin()).real*5/(4*pi)
 hp=Phi(h*z)-Phi(z/h)
 J=(lattice(1)-lattice(-1))/2
 assert (H-J)*r*r/t**3<a('.001545')
 assert hp>H>0 and 4-r*r/t**3*5*(hp-H)>a('3.95')
 assert 1-(r/t)**2<a('.9193')
 print("Borell",H,J,(H-J)*r*r/t**3,flush=True)
def scoretables():
 ctx.prec=96
 # F(M,x)/(2 phi(0) x), x=ht*u, tabulate 0<=u<=6 in steps of 1/20.
 U=[ht*i/100 for i in range(601)]
 e0=[2*phi(x) for x in U]
 def scaled(M,x):
    p=Phi(-M/rt3)
    for i,x in enumerate(U):
       f=p*e0[i]+(phi((M-x)/2)*Phi((M+3*x)/(2*rt3))+phi((M+x)/2)*Phi((M-3*x)/(2*rt3)))/2
       yield f/(2*p0)
 out=np.zeros((962,121))
 for idx in range(962):
    m=A(idx-481)/40
    v=(c/(2*p0) for c in e0) if idx==0 else scaled(m,U)
    u=next(v)
    out[idx,0]=up(p*u)
    S=0
    for i,w in enumerate(v,1):
        S+=(u+w)/2
        if not i%5:out[idx,i//5]=up(p*(S/i+ht**2/120000))
        u=w
 # 1-H_theta(u)/u
 theta=A(1)/15
 for i in range(121):
    x=A(i)/20
    z=1-(Phi(theta.sqrt()*x)-A(1)/2)/(p0*theta.sqrt()*x) if i else A(0)

    if i==0:h=[]
    h.append(up(z))
 assert (theta+2*p*ht**2)/24/400<a('.00006')
 assert np.all((out>0)&(out<.069))
 np.vstack([h,out]).tofile("scores.bin")
 print("Score table",out.max(),flush=True)
def normtables():
 import scipy.optimize as so
 import scipy.special as sp
 import math
 ctx.prec=120
 rows=[]
 for i in range(28001):
    x=A(i)/4000
    lo=Phi(x);ph=phi(x)
    if i:
        m=float(x)
        cf=sp.ndtr(-m)
        g=lambda x:x*(cf-sp.ndtr(-x))-2*(float(ph)-math.exp(-.5*x*x)/math.sqrt(2*math.pi))
        v=so.brentq(g,m+.00001,25)
        assert v>m+.00001
        for sgn in [-1,1]:
           y=A(v)+sgn*a('1e-8')
           assert sgn*(y*(Phi(y)-lo)-2*(ph-phi(y)))>0
    else:v=0.
    rows.append((v,dyad(ph),dyad(lo)))
 np.array(rows).tofile("normal.bin")
 print("Normal table",len(rows),flush=True)
if __name__=='__main__':
 for k in sys.argv[1:] or ['constants','normtables','scoretables']:globals()[k]()
