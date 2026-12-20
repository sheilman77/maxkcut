"""Quantitative centered Laplace transform at six labels."""
from flint import arb,ctx,arb_mat
from group8 import a as A,phi,Phi,part,pairing
from functools import cache
from math import comb, factorial as fac,prod
import json,sys,time
from bisect import bisect_left,bisect_right
ctx.prec=96
if not __debug__:raise RuntimeError("assertions required")
k=6
L=A(0);one=A(1)
def lo(x):return x.lower()
def hi(x):return x.upper()
def sup(x):return x.abs_upper()
def box(x,y):return x.union(y)
def q(x):return phi(x)/Phi(x)
def V(x):return x+q(x)
def abs0(x):return max(A(0),hi(x))
def maxrows(a,b):return tuple(max(c,d) for c,d in zip(a,b))
@cache
def parts(j):
    rows=[]
    for u in range(2,min(k,2*j)+1):
        for d in part(2*j,u):
            if d[0]>j or d.count(1)>2:continue
            c=pairing(d)*one/prod(fac(i) for i in d)/prod(fac(d.count(i)) for i in set(d))
            if c.is_zero():continue
            v=c/A(2**j*fac(j))*(A(fac(k-1))/fac(k-u))
            rows.append((d,c,v))
    return rows

def tabulate(x,N):
    lam=q(x)
    inc=x+lam
    p0=one;p1=inc
    M=[one,L]
    for j in range(2,N+3):
        M.append(lam*(M[-1]-p1))
        p0,p1=p1,inc*p1-(j-1)*p0
    var=one+M[2]
    grad=[M[j+1]+j*M[j-1] for j in range(1,N+1)]
    hess=[M[j+2]+(2*j+1-var)*M[j]+j*(j-1)*M[j-2] for j in range(1,N+1)]
    cap=(lam*lam).exp()*Phi(x-lam)/Phi(x)**2
    return (hi(M[2]),hi(-M[2]),hi(M[4]),hi(-M[4]),hi(lam),hi(cap),*map(sup,M[1:N+1]),*map(sup,grad),*map(sup,hess))
def prep(N,mesh):
    x=[A(i)/mesh for i in range(-mesh,6*mesh+1)]
    y=[V(t) for t in x]
    z=[float(t) for t in y]
    table=[[tabulate(box(a,b),N)for a,b in zip(x,x[1:])]]
    n=1
    while 2*n<=len(x)-1:
        part=table[-1]; table.append([maxrows(i,j)for i,j in zip(part,part[n:])])
        n*=2
    def base(l,h):
        i=bisect_left(z,float(l))-1
        j=bisect_right(z,float(h))
        while i>=0 and not y[i]<=l:i-=1
        while j<len(y) and not y[j]>=h:j+=1
        assert 0<=i<j<len(y)
        return i,j
    def full(l,h):
        i,j=base(l,h);p=(j-i).bit_length()-1
        return maxrows(table[p][i],table[p][j-(1<<p)])
    def m2low(l,h):
        i,j=base(l,h)
        return -table[0][j-1][0]
    return full,m2low

def costs(N,h,tab):
    top,big,p4,n4,lam,cap,*v=tab
    m=[one]+v[:N];g=[L]+v[N:2*N];b=[L]+v[2*N:]
    assert top<0 and big<1
    vmax=one+top
    vmin=one-big
    sq2=A(2).sqrt()
    z=h*(A('0.7')*(big**3/6)**2 + A('.5')*(m[3]**2/12)**2).sqrt()
    z+=h**2*(m[3]**2*big/16+abs0(n4)*big**2/32+big**4/32+abs0(n4*p4)/48)
    p=m[3]*big/(2*sq2)
    p+=h*(g[3]*m[3]/12+big**2*g[2]/(4*sq2)+big*m[3]*g[1]/(2*sq2))
    q=b[2]*big/4+m[3]**2/4+vmax**2*big
    for j in range(3,N+1):
        l=a=r=z0=p0=q0=L
        for d,c,w in parts(j):
            n=len(d);s=d.count(1)
            md=prod(m[i] for i in d[:n-s])
            G=H=O=L
            if s==0:
                if j>=5:
                    l+=w*k*md**2
                    if j<=6:
                        coeff=one
                        if n==2:coeff=one/sq2**(j-2)
                        if n==3:coeff=one/(4*sq2**(j-4))
                        if n==4:coeff=A("2/27").sqrt()/sq2**(j-5)
                        z0+=c*coeff*md
                for u,i in enumerate(d):
                    y=md/m[i]
                    G+=g[i]*y;H+=b[i]*y
                    for z1 in range(u):
                        t=d[z1]
                        O+=2*g[i]*g[t]*y/m[t]
            elif s==1:
                G=g[1]*md;H=b[1]*md
                O=sum(2*g[1]*g[i]*md/m[i] for i in d[:-1])
            else:
                O=2*g[1]**2*md
            a+=w*G**2
            r+=w*(H+O/A(k-1).sqrt())**2
            if j<=5:
                p0+=c*G
                q0+=c*(H+O)
        if j>=5:z+=h**(j-2)*(l.sqrt().min(z0) if j<=6 else l.sqrt())
        if j>=4:p+=h**(j-2)*(a.sqrt().min(p0) if j<=5 else a.sqrt())
        q+=h**(j-2)*(r.sqrt().min(q0) if j<=5 else r.sqrt())
    tail=(A(comb(2*N+2,N+1))/4**(N+1)/(1-h*h)*cap**k).sqrt()*h**(N-1)
    xx=2*lam
    z+=tail;p+=tail*(k*(1+xx*xx)).sqrt();q+=tail*k*(3+6*xx*xx+xx**4).sqrt()
    C=vmin-h*(A(k-1)/k).sqrt()*vmax**2-h*h*q
    err=C-h**4*p*p
    if not err>0:return None
    r=h*h*p/err.sqrt()
    if not r<1:return None
    charge=h*h*p*p/(2*err*(1-r))
    ratio=1/(1+h*h*big*big/4)
    return z,charge,ratio,p,C

