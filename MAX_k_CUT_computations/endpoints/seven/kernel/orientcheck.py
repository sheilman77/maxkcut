from s import *
from functools import cache
@cache
def stopcost(k,H,tick=2000):
    assert 0<H<1000
    t=H*tick//1000
    assert t*1000==tick*H
    f=[R(1)]*(t+1)
    for n in range(2,k+1):
        s=(R(k*(k-1))/(n*(n-1))).sqrt()/tick
        z=R(0)
        for i in range(1,t+1):
            z+=s*n*phi((i-1)*s)*f[i]
            f[i]=z.min(1)
    return sum(f[i] for i in range(1,t+1))/tick
def reorder(pf,K,step):
    points=pf['knots']
    W=pf['order']
    assert sorted(set(points))==points and all(type(i) is int for i in points)
    assert min(points)>=-13000 and max(points)<-50
    assert len(points)==len(W)+1 and all(len(row)==len(W) for row in W)
    assert all(i*step%1000==0 for i in points)
    x=[R(i)/1000 for i in points]
    def T(y):return [Q(y),phi(y),y*phi(y)/sqrt2]
    h=[[a-b for a,b in zip(T(u),T(v))]for u,v in zip(x,x[1:])]
    shift={}
    for j,row in enumerate(W):
       assert all(type(z) is int and W[i][j]==-z and 0<=(i>j)*10**6+z<=10**6 for i,z in enumerate(row))
       vec=[sum(t*w[d] for t,w in zip(row,h))/10**6 for d in range(3)]
       w=[sum(2*t*v for t,v in zip(r,vec))for r in K]
       for i in range(points[j]*step//1000,points[j+1]*step//1000):shift[i]=w
    return shift
