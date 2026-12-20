"""Directed certification of canonical tetrahedral operators. All numerical
linear-algebra factorizations serve only to nominate rational matrices."""
from flint import arb,arb_mat,ctx
from fractions import Fraction as Q
from math import factorial as fac, comb
from itertools import product
import operator4 as op
from functools import lru_cache
import sys,time,json,math,argparse
import numpy as np
from pathlib import Path
def ar(q):
    if isinstance(q,arb):return q
    q=Q(q)
    return arb(q.numerator)/q.denominator
def lb(x):return Q(str(x.lower().fmpq()))
N=13
def read(path):
    return json.loads(Path(path).read_text(),parse_float=Q)
@lru_cache(None)
def noise(ch):
    B=op.basis(ch,N)
    H=arb_mat(len(B),len(B))
    C=[{} for _ in range(3)]
    C1=[{} for _ in range(3)]
    for (i,a,b,c),row in op.rotations(ch,N).items():
        d=a+b+c
        x={j:v*(arb(n)/m).sqrt() for j,v,n,m in row}
        s=-3*ar('-1/3')**d
        for j,v in x.items():
            for k,w in x.items():H[j,k]+=s*v*w
        if d==0:C1[i].update(x)
        if d==1:
            l=(a,b,c).index(1)
            if i!=l:
                z=C[3-i-l]
                for j,v in x.items():z[j]=z.get(j,arb(0))+(v if i<l else -v)
    def strip(C):
        z=[row for row in C if row]
        assert len(z)<=1
        return z[0] if z else {}
    return H,strip(C),strip(C1)
def eliminate(A,C):
    if not C:return
    i=max(C,key=lambda j:float(abs(C[j])))
    assert abs(C[i])>0
    z={j:-C[j]/C[i] for j in C if i!=j}
    for j,x in z.items():
        for k in range(A.nrows()):A[j,k]+=x*A[i,k]
    for j,x in z.items():
        for k in range(A.nrows()):A[k,j]+=x*A[k,i]
    for j in range(A.nrows()):A[j,i]=A[i,j]=0
    A[i,i]=1
