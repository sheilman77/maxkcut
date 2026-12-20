from base import *
from flint import fmpz_mat,fmpz_poly
from functools import lru_cache
def down(x,n=52):return int((x*2**n).lower().floor().fmpz())
N=124
slices=8
J0=4
@lru_cache(None)
def weights():
 # kernels (1+cos)^j, j=1..N
 C=arb_mat([[A(comb(2*j,j+k))/2**j if k<=j else A(0)for k in range(N+1)]for j in range(1,N+1)])
 def h(x):
    x=A(x)
    v=arb_mat([[x*x]]+[[(1-(2*x*k).cos_pi())/(pi*k)**2]for k in range(1,N+1)])
    return C*v
 b=h(1/A(3))
 a=12*h(1/A(2))-18*b
 rows0=[];rows1=[]
 def row(y):return (a+(3*b-h(y)-2*h((1-y)/2))*(6/(1-3*y)**2)).entries()
 def ratios(r):
    # D at y=(1-r)/3 divided by r^2/6, and at y=(1+2r)/3 divided by r^2/6
    if r==0:
       k=[p-A(1)/2**j for j,p in enumerate(a.entries(),1)]
       return k,[4*t for t in k]
    t0=row((1-r)/3) if r<1 else [A(0)]*N
    t1=[4*v for v in row((1+2*r)/3)]
    return t0,t1
 ll=[A(0)]+[(1+A(i)/slices)*2**(-j-1)for j in range(J0-1,-1,-1)for i in range(slices)]+[A(1)]
 prev=ratios(A(0))
 for r in ll[1:]:
    v=ratios(r)
    assert all(t>0 for t in v[1]),(r,[(i,t)for i,t in enumerate(v[1]) if not t>0][:3])
    assert r==1 or all(t>0 for t in v[0])
    rows0.append([down(a/2**j,42)for j,a in enumerate(v[0],1)])
    rows1.append([down(a.min(b)/2**j,42)for j,(a,b)in enumerate(zip(v[1],prev[1]),1)])
    prev=v
 return fmpz_mat(rows0+rows1)
@lru_cache(None)
def grid(M):
    C=weights()
    n=10*M
    z=[6*(-A(i)/M).exp()for i in range(n+1)]
    rows=[];W=[]
    i1=[A(1)/(2**(2*j+1)*factorial(j)*factorial(j+1))for j in range(56)]
    for j in range(2*n+1):
        t=36*(-A(j)/M).exp()
        if j>=2:W.append(down(t*cpoly(t*t,i1),48))
        row=[];v=(-t).exp()
        for h in range(1,N+1):
            v=v*(2*t)/h
            row.append(down(v,42))
        rows.append(row)
    B=fmpz_mat([[min(a,b)for a,b in zip(u,v)]for u,v in zip(rows,rows[2:])])
    T=(C*B.transpose()).tolist()
    K=[fmpz_poly([int(c)>>36 for c in row])for row in T]
    return z,K,fmpz_poly(W),W,B.transpose().tolist()

@lru_cache(None)
def nodes(s,J):
    c=A(1)/3
    C=arb_mat([[A(comb(2*j,j+k))/2**j if k<=j else A(0)for k in range(N+1)]for j in range(1,N+1)])
    @lru_cache(None)
    def h(b):
      x=A(b)/(6*s*(2**J))
      v=arb_mat([[x*x]]+[[(1-(2*x*k).cos_pi())/(pi*k)**2]for k in range(1,N+1)])
      return C*v
    base=2*s*(2**J)
    H=h(base)
    a=12*h(base*3//2)-18*H
    T=[[down(-t/2**i,44)for i,t in enumerate(a.entries(),1)]]
    geo=[]
    for j in range(J):
        for b in range(s,2*s+1):
           for d in range(b+1):
              e=2**(J-j-1)
              r=A(b)/(2**(j+1)*s)
              l=A(d)/(2**(j+1)*s)
              S=r*r/6+l*l/2
              V=[-2*b*e,(b-3*d)*e,(b+3*d)*e]
              P=[(c+A(v)/(3*base)).sin_pi()/pi for v in V]
              U=a*S+3*H
              for v in V:U=U-h(base+v)
              T.append([max(0,down(t/2**i,44))for i,t in enumerate(U.entries(),1)])
              m=(3*c.sin_pi()/pi-sum(P))/A(3).sqrt()
              L=[S,m.max(0),r/A(6).sqrt(),l/A(2).sqrt(),((P[1]+P[2]-2*P[0])/A(6).sqrt()).max(0),((P[2]-P[1])/A(2).sqrt()).max(0)]
              geo.append([max(0,down(x,48))for x in L])
    return fmpz_mat(T),geo
def corner(s,J,mass,B):
    from make import conv
    W=fmpz_mat([[u*v>>102 for u,v in zip(mass,conv(fmpz_poly([int(x)for x in row]),mass))]for row in B])
    A=(nodes(s,J)[0]*W).transpose()
    return [[int(y)>>44 for y in row] for row in A.tolist()]
