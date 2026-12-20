"""Quantitative centered Laplace transform at seven labels."""
from flint import arb,ctx,arb_mat
from group8 import a as A,phi,Phi,part,pairing
from functools import cache
from math import comb, factorial as fac,prod
import json,sys,time
from bisect import bisect_left,bisect_right
ctx.prec=96
if not __debug__:raise RuntimeError("assertions required")
k=7;C0=A(".4")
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
    grad=[M[j+1]+C0*j*M[j-1] for j in range(1,N+1)]
    hess=[M[j+2]+(2*C0*j+1-var)*M[j]+C0*C0*j*(j-1)*M[j-2] for j in range(1,N+1)]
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
    z=h*(A('.625')*(big**3/6)**2 + A('.5')*(m[3]**2/12)**2).sqrt()
    z+=h**2*(m[3]**2*big/16+abs0(n4)*big**2/32+big**4/32+abs0(n4*p4)/48)
    p=m[3]*big/(2*sq2)
    p+=h*(g[3]*m[3]/12+big**2*g[2]/(4*sq2)+big*m[3]*g[1]/(2*sq2))
    q=b[2]*big/4+m[3]**2/4+g[1]**2*big
    memo={(): (one,L,L,L)}
    def fill(d):
        if d in memo:return memo[d]
        m0,g0,h0,o0=fill(d[:-1]);i=d[-1]
        memo[d]=m0*m[i],g0*m[i]+m0*g[i],h0*m[i]+m0*b[i],o0*m[i]+2*g0*g[i]
        return memo[d]
    for j in range(3,N+1):
        l=a=r=z0=p0=q0=L
        for d,c,w in parts(j):
            md,G,H,O=fill(d)
            n=len(d)
            if d[-1]>1 and j>=5:
                l+=w*k*md**2
                if j<=7:
                    coeff=one
                    if n==2:coeff=one/sq2**(j-2)
                    if n==3:coeff=one/(4*sq2**(j-4))
                    if n==4:coeff=A("2/27").sqrt()/sq2**(j-5)
                    z0+=c*coeff*md
            a+=w*G**2
            r+=w*(H+O/A(k-1).sqrt())**2
            if j<=5:
                p0+=c*G
                q0+=c*(H+O)
        if j>=5:z+=h**(j-2)*(l.sqrt().min(z0) if j<=7 else l.sqrt())
        if j>=4:p+=h**(j-2)*(a.sqrt().min(p0) if j<=5 else a.sqrt())
        q+=h**(j-2)*(r.sqrt().min(q0) if j<=5 else r.sqrt())
    rat=(A(k-1)/k).sqrt()
    def tail(l,r):
        a=A(comb(2*l,l))/4**l*prod(range(2*l+1,2*l+r+1))
        ratio=one if r==0 else A((2*l+r+1)*(2*l+r+2))/(4*(l+1)**2)
        assert h*h*ratio<1
        return h**(N-1)*(cap**k*a/(1-h*h*ratio)).sqrt()
    z+=tail(N+1,0)
    p+=tail(N+1,1)+C0*rat*tail(N,1)
    q+=tail(N+1,2)+2*C0*rat*tail(N,2)+(C0*rat)**2*tail(N-1,2)+big*tail(N+1,0)+C0**2*rat*tail(N,0)
    C=vmin-(1-C0)**2*h*rat/(1+h*rat)-h*rat*g[1]**2-h*h*q
    err=C-h**4*p*p
    if not err>0:return None
    r=h*h*p/err.sqrt()
    if not r<1:return None
    charge=h*h*p*p/(2*err*(1-r))
    ratio=1/(1+h*h*big*big/4)
    return z,charge,ratio,p,C

def generate(N,mesh,hlist,div,scaled,umax,emax,capprof='g80.json',dataout=None):
    start=time.monotonic()
    S,K,d,pr,*_=json.load(open(capprof))['curve']
    assert scaled or capprof=="r730.json"
    shifts=[0]*71
    S=[A(i)/1000 for i in S];K=[A(i)/1000 for i in K]
    d=one if scaled else A(d)/1000;pr=A(pr)/1000
    Y=K+[A(2000)]; B=[S[0]*K[0]]
    for i in range(1,len(Y)):B.append(B[-1]+S[i]*(Y[i]-Y[i-1]))
    def fn(t):
        i=max(i for i in range(len(K)) if Y[i].lower()<=t.upper())
        return B[i]+S[i+1]*(t-Y[i])
    def inv(t,u):
        c=fn(t)
        assert B[0]+d*u*(Y[0]-pr)<c<B[-1]+d*u*(Y[-1]-pr)
        ans=None
        for i in range(len(K)):
            v=S[i+1]+d*u
            assert v>0
            w=Y[i]+(c-(B[i]+d*u*(Y[i]-pr)))/v
            if w<Y[i] or w>Y[i+1]:continue
            ans=w if ans is None else ans.union(w)
        assert ans is not None
        return ans
    full,low2=prep(N,mesh)
    print("table",time.monotonic()-start,flush=True)
    hlist=[A(h) for h in hlist]
    profits={h:[] for h in range(len(hlist))}
    eta=[A(j)/1000 for j in range(-umax,741,20)] if scaled else [A(j)/1000 for j in range(-umax,151,10)]
    if eta[-1]<A(149)/1000:eta.append(A(150)/1000)
    panels=[box(a,b) for a,b in zip(eta,eta[1:])]
    assert div==10 and k==7
    for j in range(10,51):
      shift=A(shifts[j])/1000
      for i in range(div):
        a=A((j-7)*div+i)/(20*div); b=A((j-7)*div+i+1)/(20*div)
        if any(a.upper()<t.lower() and t.upper()<b.lower() for t in K):raise ValueError((a,b))
        slope=S[sum(t<(a+b)/2 for t in K)]
        wl=Phi(a)**k*slope*(b-a)
        wu=Phi(b)**k*slope*(b-a)
        al=[inv(a,u) for u in eta]
        bu=[inv(b,u) for u in eta]
        l=[(min(al[i].lower(),al[i+1].lower())+q(b)+shift*p).lower() for i,p in enumerate(panels)]
        r=[(max(bu[i].upper(),bu[i+1].upper())+q(a)+shift*p).upper() for i,p in enumerate(panels)]
        if not (min(l)>A('.54') and max(r)<=A('5.7')):continue
        tab=full(min(l),max(r))
        if not tab[0]<0:continue
        v=[low2(x,y) for x,y in zip(l,r)]
        for ind,h in enumerate(hlist):
            c=costs(N,h,tab)
            if not c:continue
            z,w,ratio,p,C=c
            naive=wl*(tab[0]**2/4-z)*ratio-wu*w
            if naive>0:
                gains=(wu*(z*ratio+w)).upper()
                profits[ind].append(([y*(wl*ratio).sqrt()/2 for y in v],gains,naive.lower()))
    for ind,h in enumerate(hlist):
        a,b,c=zip(*profits[ind])
        M=arb_mat(list(a))
        P=M.transpose()*M
        low=min(P[i,j].lower() for i,x in enumerate(panels) for j,y in enumerate(panels) if not x**2+y**2>A(emax))
        cap=A('.30475')
        assert (low-sum(b))/cap>A(dataout)
        print('h',float(h),'num',len(b),'point',float(sum(c)/cap),'score',(low-sum(b))/cap,'time',time.monotonic()-start,flush=True)
if __name__=='__main__':
    generate(15,1500,['.5'],10,False,270,'.088','r730.json','.08995')
    generate(16,1800,['.55'],10,True,980,'2','t71.json','.10673')

