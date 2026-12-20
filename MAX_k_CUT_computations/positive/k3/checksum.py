from spec import *
def checksmall():
 ph=1/(2*pi).sqrt()
 y=A('9.5')
 t=A('.6')*y
 cost=2*ph*(1+2/(3*y*y))+pi*y*ph*(-t*t/2).exp()/t
 assert cost*6/(2*pi)<A('.7692')
 b=base(1)[1]
 r=A('.05')
 assert (r**3+2*r/(1-2*r))/b<1
 print('small-rho and profile tail passed',float(cost*6/(2*pi)),flush=True)
checksmall()
