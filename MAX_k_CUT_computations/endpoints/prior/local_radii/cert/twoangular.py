"""Dyadic upper Gaussian masses and a stochastically smaller angular maximum.
Use the angle vector only for nonnegative, nonincreasing test functions.
"""
from flint import arb as T,ctx
from math import isqrt
from functools import lru_cache
import sys,numpy as np
ctx.prec=180
if not __debug__:raise RuntimeError("Enable assertions")
# x_j = j/N, angular maximum normalized by the length of each projected unit vector.
N=500000
S=1<<46
def upper(p):
    v=float(p)*(1+1.e-13)
    assert T(v)>p and p>0
    return v
def ceiling(p):
    r=int((S*p).upper().ceil().unique_fmpz())+1
    assert T(r)/S>p
    return r
def isceil(a,b):
    return isqrt((a-1)//b)+1 if a>0 else 0
@lru_cache(None)
def cdf(m):
    assert 3<=m<=15
    if m==3:
        low=[0 if i*2<=N else max(0,-ceiling(-1+3*(T(i)/N).acos()/T.pi())) for i in range(N+1)]
        hi=[0 if i*2<=N else min(S,ceiling(1-3*(T(i)/N).acos()/T.pi())) for i in range(N+1)]
        low[-1]=S
        return low,hi
    prev,post=cdf(m-1)
    d=(T(m-1)/2).gamma()/(T.pi().sqrt()*(T(m-2)/2).gamma())
    low=[0];high=[0]
    def wt(i):return (T(m)/N)*d*((1-(T(i)/N)**2)**(T(m-4)/2) if m>4 else 1)
    old=wt(0)
    for i in range(1,N+1):
        l=i-1
        lo=min(N,isqrt((m*l*l*N*N)//((m-2)*(N*N-l*l))))
        hi=N if i==N else min(N,isceil(m*i*i*N*N,(m-2)*(N*N-i*i)))
        # The spherical density is nonincreasing for m>=4 and the previous cdf is nondecreasing.
        new=wt(i) if i<N or m==4 else T(0)
        high.append(min(S,high[-1]+(ceiling(old)*post[hi]+S-1)//S))
        low.append(max(0,low[-1]+max(0,-ceiling(-new))*prev[lo]//S))
        old=new
    assert low[-1]<=S and high[-1]==S
    low[-1]=S
    return low,high
def make(k,nb=100):
    m=k-2
    F0,F=cdf(m)
    assert F[-1]==S
    vals=[F[min(N,isceil(m*j*j*N*N,(m-1)*nb*nb))]for j in range(nb+1)]
    lower=[F0[min(N,isqrt((m*j*j*N*N)//((m-1)*nb*nb)))]for j in range(nb+1)]
    mass=np.array([max(0,b-a)for a,b in zip(lower,vals[1:])],dtype=np.int64)/S
    print(k,'interval masses',mass.sum(),flush=True)
    assert vals[0]==0 and vals[-1]==S
    angles=np.diff(np.array(vals,dtype=np.int64))
    assert np.all(angles>=0)and angles.sum()==S
    # w=(X_i+X_j)/2 ~ N(0,m/(2k)); Y is independent, R^2 ~ chi^2_{m-1}.
    def cdfw(t):return (-(T(t)/100)*(T(k)/m).sqrt()).erfc()/2
    w=np.array([upper(cdfw(i+1)-cdfw(i) if i<0 else cdfw(-i)-cdfw(-i-1))for i in range(-300,500)])
    def tail(t):return ((T(t)/50)**2/2).gamma_upper(T(m-1)/2,regularized=1)
    r=np.array([upper(tail(i)-tail(i+1))for i in range(400)])
    a=angles/S
    print(k,nb,w.sum(),r.sum(),a.sum(),(a*np.arange(nb)).sum()/nb,flush=True)
    np.savez('tmass%d.npz'%k,w=w,r=r,a=a,p=mass)
if __name__=='__main__':
    for k in map(int,sys.argv[1:] or [5,6,7]):make(k)
