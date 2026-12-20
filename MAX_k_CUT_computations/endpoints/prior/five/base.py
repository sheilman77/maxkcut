"""k=5 support calculations. Python >=3.11, python-flint 0.9.0."""
from flint import arb,arb_mat,acb,ctx
from math import comb, factorial as fac, isqrt
from fractions import Fraction as Q
from pathlib import Path
from functools import cache
from array import array
import subprocess, time, os
if not __debug__: raise RuntimeError('turn assertions on')
ctx.prec=480
def a(x):
 x=Q(x)
 return arb(x.numerator)/x.denominator
def up(x,s=1):
 return int((x*s).upper().ceil().unique_fmpz())
def low(x,s=1):
 return -up(-x,s)
def dot(u,v):
 return sum(x*y for x,y in zip(u,v))
pi=arb.pi(); n=4; k=5
r=a('1/4'); t=a('.93'); v=a('.26'); A=a('.927738'); b=a('3.984'); c=a('.275718')
D=15
da=10**13; dp=10**6; dw=10**15
# nominal coefficient of y^2-R^2/4; other test fields are orthonormal
q=a('.068')
def baseconstants():
 ctx.prec=145
 assert 1-r**2/t**2<A
 z=(arb(2)/k-1).erfinv()*arb(2).sqrt();e=((1-t)/(1+t)).sqrt()
 h=((e*z/arb(2).sqrt()).erf()-(z/e/arb(2).sqrt()).erf())/2
 H=acb.integral(lambda x,analytic:(-(z*z)/(1+x.sin())).exp(),-t.asin(),t.asin()).real*k/(4*pi)
 assert h>H>0
 assert n-r**2/t**3*(k*(h-H))>b
 # S_* taken from the reference lattice certificate.
 assert n*(arb(1)/5-a('.123390604933881'))-r**2/t**3*H>c
 mu=acb.integral(lambda x,analytic:x*(-x*x/2).exp()*((1+(x/arb(2).sqrt()).erf())/2)**4,-10,10).real*5/(2*pi).sqrt()
 assert abs(mu-a('1.162964473640520'))+5*(-arb(50)).exp()<a('2e-14')
 ctx.prec=480
def field():
 """Return monomial matrix of 2 A v R z-P(R,z), cost T and coefficient E."""
 M=[[arb(0) for j in range(D+1)] for i in range(D+1)]
 M[1][1]=2*A*v
 M[2][2]=-q;M[2][0]=q/n
 T=5*q*q*arb(3)/2/(4*r)
 E=2*q*q/(4*r*k)
 for d in [4,5,6,7,9,11,13,15]:
    w=(t**(d-3)-r**(d-3))*r*r if d%2 else r**(d-1)
    for l in range(1,d+1):
        if (d-l)%2:continue
        h=(d-l)//2
        s=a('.492').acos()
        cap=((l*s).sin()/l-((l+2)*s).sin()/(l+2))/pi
        g=arb(2)+arb(l)/2
        rad=g.gamma()*(g-2).rising(h)/fac(h)*(arb(fac(h))/fac(h+l+1)).sqrt()
        coef=cap*rad*a('.91')
        T+=w*coef**2*5
        if l==2:E+=w*coef**2*4/15
        scale=2*w*coef*(arb(fac(h))/fac(h+l+1)/2**l).sqrt()
        for j in range(h+1):
            for m in range(l//2+1):
                f=scale*(-1)**(j+m)*comb(h+l+1,h-j)*comb(l-m,m)*2**(l-2*m)/fac(j)/2**j
                M[l+2*j][l-2*m]-=f
 # tail R>12 includes every score evaluated at z=0.492 or |z|<=1, and all prices up to 3
 # I[j] upper bounds integral from 12 of u^(j+1) exp(-u*u/2)
 x=(-arb(72)).exp()
 I=[x,146*x]
 for j in range(2,D+3):I.append(12**j*x+j*I[j-2])
 assert (sum(I[i+2]*sum(map(abs,M[i])) for i in range(D+1))+120*I[4])<a('1e-12')
 return M,T,E
if __name__=='__main__':
 baseconstants()
 M,T,E=field()
 print('K,E',float(c+5*A*v*v-T),float(E),'T',float(T))
