"""Klein-symmetric Hermite operators for canonical tetrahedral flows."""
import math
from functools import lru_cache
CHARS=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
def keys(N):
    return [(a,b,c) for a in range(N+1) for b in range(N-a+1) for c in range(N-a-b+1)]
def basis(ch,N):
    return [(i,a,b,c) for i in range(3) for a,b,c in keys(N) if ch[i]==(-1)**(a+c+1)]
@lru_cache(None)
def coefficients(a,c):
    out=[]
    for j in range(a+c+1):
        k=a+c-j
        x=sum(math.comb(a,l)*math.comb(c,j-l)*(-1)**(c-j+l) for l in range(max(0,j-c),min(j,a)+1))
        if x:out.append((j,k,x,2*math.factorial(j)*math.factorial(k),math.factorial(a)*math.factorial(c)*2**(a+c)))
    return out
def rotations(ch,N):
    base=basis(ch,N)
    out={}
    for t,(i,a,b,c) in enumerate(base):
        l,h=sorted({0,1,2}-{i})
        for j,k,x,num,den in coefficients(a,c):
            idx=[0,0,0];idx[i],idx[l],idx[h]=b,j,k
            coord=l if ch[l]*(-1)**(b+k)==1 else h
            out.setdefault((coord,*idx),[]).append((t,-x,num,den))
    return out
@lru_cache(None)
def He(n):
    if n==0:return (1,)
    p=[0]+list(He(n-1))
    if n>=2:
        for i,v in enumerate(He(n-2)):p[i]-=(n-1)*v
    return tuple(p)
@lru_cache(None)
def prod(a,b):
    p=[0]*(a+b+1)
    for i,x in enumerate(He(a)):
        for j,y in enumerate(He(b)):p[i+j]+=x*y
    return [(i,x) for i,x in enumerate(p) if x]
def plane_indices(d,par):
    return [(b,c) for b in range(d+1) for c in range(par,d-b+1,2)]
