from small_coeff import *
from math import comb
def Fourier(t,c,n):
    I=C(0,1)
    f=(-t*t/2).exp()*Phi(c-I*t)
    g=(I*t*c).exp()*phi(c)/f
    raw=[C(1),I*t-g]
    for j in range(2,7):raw.append((j-1)*raw[j-2]+I*t*raw[j-1]-c**(j-1)*g)
    def mc(j):return sum(comb(j,i)*raw[i]*(-raw[1])**(j-i) for i in range(j+1))
    m,h,o,p=[mc(i) for i in (2,3,4,6)]
    y=o-3*m*m
    return [v*f**n for v in (
       C(1),m,m**2,m**3,o-m*m,(1-m)**2,m*(o-m*m),h*h,
       (p-6*m*o+9*m**3-h*h+n*h*h-6*(1-m)*y+9*(1-m)**2*m)/6,
       (1-m)**2*m,
       (-3*(1-m)*y+9*(1-m)**2*m)*(R(n-1)/3).sqrt()/6)]
def bound(c,n):
    c=c*(R(n+1)/n).sqrt()
    def get(j):
        return C.integral(lambda t,an: Fourier(t,c,n)[j],0,12,rel_tol=R('1e-8'),abs_tol=R('1e-9')).real*(R(2*n)/R.pi()).sqrt()+R(0,num('1e-8'))
    a,b,d,e,f,g,h,j,A,y,Z=[get(i) for i in range(11)]
    print(n,c,j,flush=True)
    assert j>0
    B=(h+abs(j)+(n-1)*y.max(0))/2
    eig=(A+B+((A-B)**2+4*Z**2).sqrt())/2
    assert all(z.is_finite() for z in (a,b,d,e,f,g,h,j,A,y,Z,B,eig))
    return max(v.upper() for v in (a,b,d,e,(f+n*g.max(0))/2,eig))
for n,t,w in [(16,'.75','.0107'),(16,'1.1','.129'),(15,'.75','.0151'),(15,'1.1','.148')]:
    z=bound(num(t),n)
    print(n,t,z,flush=True)
    assert z<num(w)
