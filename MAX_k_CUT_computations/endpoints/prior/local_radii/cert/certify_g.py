"""Certified lower tables for the simplex interface derivative, k=5..17.

The (i,j) entry is valid on [(i-300)/100,(i-299)/100] x [j/50,(j+1)/50]
for the pair mean and the norm of the remaining centered coordinates.
See the corresponding proof for the quadrature estimate.
"""
import numpy as np
from flint import arb,ctx
from functools import lru_cache
import sys
if not __debug__:raise RuntimeError("Enable assertions")
ctx.prec=96
S=1<<31
h=5000
unit=10**6
N=10*h
root=arb(2).sqrt()
p0=1/(2*arb.pi()).sqrt()
def phi(x):return p0*(-x*x/2).exp()
def Phi(x):return (-x/root).erfc()/2
def lower(x):
    v=int(x.lower().floor().unique_fmpz())
    assert v-1<x
    return v-1
@lru_cache(None)
def cdf():
    m=np.array([max(0,lower(S*Phi(arb(i)/h)))for i in range(-N,N+2)],dtype=np.uint64)
    assert S<32*h*h*3
    assert m.max()<=S and np.all(m[1:]>=m[:-1]) and m[0]==0
    return m
def tables(k):
    assert 5<=k<=17
    # Strip |Im t|<=2, step 1/8; 2*8e^(2k)/(e^(32pi)-1) < 1e-24.
    assert 16*arb(2*k).exp()/((32*arb.pi()).exp()-1)<arb('1e-24')
    # Bracket the shifted coordinates on a sub-grid.
    n=k-1;m=k-2
    a=1/arb(n*n-1).sqrt()
    d=a/arb(m*(m-1)).sqrt()
    T=h*unit
    U=np.array([lower(-a*k*i*T/(100*m))for i in range(-299,501)],dtype=np.int64)[:,None]
    V=np.array([lower(d*j*T/50)for j in range(1,401)],dtype=np.int64)[None,:]
    W=np.array([lower(-d*(m-1)*j*T/50)for j in range(1,401)],dtype=np.int64)[None,:]
    assert np.max(abs(U))<10*T and np.max(abs(V))<10*T and np.max(abs(W))<10*T
    f=cdf()
    def lookup(raw):
        v=np.clip(raw+N*unit,0,2*N*unit)
        t,j=np.divmod(v,unit)
        j=j.astype(np.uint64)
        w=(f[t]*(unit-j)+f[t+1]*j)//unit
        # Linear interpolation error <= 1/(32 h^2) since |Phi''|<1/4.
        return np.maximum(w,3)-3
    assert S*unit<2**64 and S*S<2**64 and T%8==0
    out=np.zeros((800,400),dtype=np.uint64)
    norm=0
    for i in range(-96,97):
        z=arb(i)/8
        coeff=max(0,lower(S*root*n*a*phi(z)*(phi(z)+z*Phi(z))/8))
        if not coeff:continue
        norm+=coeff
        F=lookup(U+W+i*(T//8))
        G=lookup(U+V+i*(T//8))
        for _ in range(m-1):F=(F*G)>>31
        out+=(F*coeff)>>31
    assert norm<S and out.min()>1 and out.max()<S
    return (out-1).astype(np.float64)/S
if __name__=='__main__':
    for s in sys.argv[1:] or ['5']:
        k=int(s)
        h0=tables(k)
        print(k,h0.shape,h0.min(),h0.max(),flush=True)
        np.save('certg%d.npy'%k,h0)
