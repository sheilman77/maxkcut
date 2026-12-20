"""Outward-rounded bounds for the angular maximum distribution."""
from flint import arb as T,ctx
from math import isqrt
from functools import lru_cache
import sys,numpy as np
ctx.prec=100
if not __debug__:raise RuntimeError("Enable assertions")
# x_j = j/N, angular maximum normalized by the length of each projected unit vector.
N=50000
S=1<<46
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
