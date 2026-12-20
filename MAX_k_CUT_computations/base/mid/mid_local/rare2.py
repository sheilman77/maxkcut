from coeff import *
from math import comb
def central(j,t):
    b=lam(t)
    raw=[1,-b]
    for i in range(2,j+1):raw.append(-b*t**(i-1)+(i-1)*raw[i-2])
    return sum(comb(j,i)*v*b**(j-i)for i,v in enumerate(raw))
def rare(n,c,h):
    t=c*(R(n+1)/n).sqrt()-h/R(n).sqrt()
    m2,m3,m4,m6=[central(i,t)for i in (2,3,4,6)]
    m=m2
    q=(m4-m*m+n*(1-m)**2)/2
    d=3*(m*(m4-m*m)+m3**2)/2
    A=(m6-6*m*m4+9*m**3-m3*m3).sqrt()+3*(1-m)*m.sqrt()
    B=3*(1-m)*(R(n-1)*m/3).sqrt()
    l=(A*A+n*m3**2)/6
    r=B**2/6+d/3
    eig=(l+r+((l-r)**2+4*(A*B/6)**2).sqrt())/2
    return max(x.upper()for x in [R(1),q,eig])*Phi(t)**n/Phi(-h)
