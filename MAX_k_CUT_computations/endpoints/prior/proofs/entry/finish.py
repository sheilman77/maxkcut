"""Assemble centroid entry estimates. All certificates interpreted as decimals."""
from collections import defaultdict
import csv
from slice import *
def get(file):
    data=defaultdict(lambda: defaultdict(list))
    prices={}
    for line in open(file):
        k,l,x0,a0,a1,left,right,beta=line.split()
        assert prices.setdefault((k,l),(x0,a0,a1))==(x0,a0,a1)
        data[int(k)][int(l)].append((R(x0),R(a0),R(a1),int(left),int(right),R(beta)))
    for k in data:
        for j in range(3):
            rows=data[k][j]
            xl,xh=[(0,600),(50,150),(66,134)][j]
            for x0,a0,a1,l,h,beta in rows:
                assert l==xl and h>l
                assert beta>0 and a1>dataV(x0) and a1<2*a0
                xl=h
            assert xl==xh
    return data
def dataV(x):return x+phi(x)/Q(-x)
def startup(k):
    n,mu,F,m,p,f,A2,A3,c,lam,r,d,tail,Lt=scores(k)
    g=2*R(k).log()
    zsq=(k*g+2*k*(-R(1)).exp()-k*k*F+R(k*k)/(2*n)+R(k*k)/(2*n*n))/(n-g)
    assert zsq>0 and n>g and (1+zsq.sqrt())*g.sqrt()/m[1]<6
    h=R('2.40') if k<25 else R('2.95')
    E=R('.5')-F-A3+(R('.5')-1/R(k)-A2)/n+R('.5')/n**2+lam*k*((1+h*h)*Q(h)-h*phi(h))
    H=R('1.4') if k<25 else R(0)
    if k<25:
        a=(R(k)/n).sqrt()
        G=acb.integral(lambda z,_:k*phi(z)*Q(-z)**n*(H-a*z)**2,-14,H/a,rel_tol=R('1e-22'),abs_tol=R('1e-22')).real+R(0,'1e-27')
        E+=lam*G
    C=h*lam*m[1]
    return (n*mu**2-F-C,R(n**3)/k**2,C,R(0),E),H
