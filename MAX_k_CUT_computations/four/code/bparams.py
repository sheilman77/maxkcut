"""Bernstein coefficients of the signed budget after multiplication by x=r/R."""
from compact_check import *
from math import comb
N=14
R=rho
degrees=tuple(d for d in range(2,15) if d!=3)
def params_at(j):
 def coeff(d):return Q(comb(j,d),comb(N,d))
 assert 1<=j<=N
 A=(coeff(1)-R**2*coeff(3)/t**2)/aa
 B={d:(R**(d-1)*coeff(d) if d%2==0 else R**2*t**(d-3)*coeff(3)-R**(d-1)*coeff(d))/weights(d)/A for d in degrees}
 assert 0<A and min(B.values())>=0
 # Uniform bound over omitted signed chaos. Includes all d>=15.
 # x r^14 <= R^14 x^14 and sum_d E_d<=1.
 U=sum((-a(R))**(d-1)*energy(d)*a(coeff(d)) for d in range(1,N+1))-a(R**14*coeff(14))
 T=a(t)
 z=arb(2).sqrt()*a('-1/2').erfinv()
 theta=T.asin()
 integral=acb.integral(lambda s,an:(-acb(z*z)/(1+s.sin())).exp(),-theta,theta)
 assert integral.is_finite() and integral.imag.contains(0)
 hh=integral.real/pi
 w=((1-T)/(1+T)).sqrt()
 hp=((w*z/arb(2).sqrt()).erf()-(z/w/arb(2).sqrt()).erf())/2
 C=4*(hp-hh)
 assert hp+C/2>0
 c=(U-hh*a(R**2*coeff(3))/T**3)/a(A)
 b=(3*a(2*coeff(1)-coeff(2))-C*a(R**2*coeff(3))/T**3)/a(A)
 assert b>a('2.9')
 return B,b,c

def scale_fields(p,B):
 C,Z,xi=p
 return {d:[[B[d]*e for e in row]for row in m]for d,m in C.items() if B[d]},Z,xi
