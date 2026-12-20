from spec import *
from angular import grid,slices,J0
from flint import fmpz_poly
import numpy as np
from functools import lru_cache
def down(x,n=52):return int((x*2**n).lower().floor().fmpz())
def up(x,n=52):return int((x*2**n).upper().ceil().fmpz())
def conv(h,v):
    n=len(v)
    y=h*fmpz_poly(v[::-1])
    return [int(y[n-1+i])for i in range(n)]
def radial(l,r,M,eps,prt=True):
    z,K0,W0,W=grid(M)
    x,vw,h,delta,cost=start(l,r,False)
    der=[(i+1)*a for i,a in enumerate(vw[1:])]
    mass=[];D=[];f=[]
    err=A(0)
    for a,b in zip(z[1:],z[:-1]):
        m=(a+b)/2
        Z=a.union(b)
        y=Z*x.sqrt()
        Y=m*x.mid().sqrt()
        p=P(Y)+dP(y)*(y-Y)
        H=cpoly(m*m,vw)*(-x.mid()*m*m/2).exp()
        G=cpoly(Z*Z,vw)
        dG=Z*(2*cpoly(Z*Z,der)-x*G)*(-x*Z*Z/2).exp()
        G0=H+(Z-m)*dG-(x-x.mid())*Z*Z/2*G*(-x*Z*Z/2).exp()
        val=p/y*(G0-h)
        d=(y*(y*y/2).exp()/p).lower()
        v=down(l/r*((-a*a/(2*l)).exp()-(-b*b/(2*l)).exp()),56)
        mass.append(v)
        zz=A(v)/2**56*d*delta
        ff=down(val.mid(),24)
        f.append(ff)
        e=abs(val-A(ff)/2**24).upper()
        err+=zz*e*e*(1-eps)/eps
        D.append(down(zz*(1-eps),62))
    K=[[a*b for a,b in zip(mass,conv(kk,mass))] for kk in K0]
    const=A(sum(a*j*j for a,j in zip(D,f)))/2**110
    gain=const-cost-err
    assert gain>0 and min(mass)>0 and min(D)>0 and min(min(v) for v in K)>=0
    if prt:print('rho',float(l),float(r),'const',float(const),'cost',float(cost),'err',float(err),'gain',float(gain),flush=True)
    return D,f,K,mass,W0,np.array(W,dtype=float)*2**-48,gain
def sg(s):
    p=[]
    for j in range(9):
        for a in range(s+1):
            r=(1+a/s)*2**(-j-1)
            for b in range(2*s+1):
               t=b/(2*s)
               p.append([-r/3,r*(1/6-t/2),r*(1/6+t/2)])
    u=np.array(p+[[0]*3])
    V=np.sin(np.pi*(u+1/3))/np.pi
    P=V-V.mean(1)[:,None]
    m=(3*np.sin(np.pi/3)/np.pi-V.sum(1))/np.sqrt(3)
    s=np.sum(u*u,1)
    R=-3*u[:,0]
    dx=(u[:,2]-u[:,1])**2/6
    dy=np.maximum(0,R*R/6-dx)
    idx=np.zeros_like(s,dtype=int)
    for j in range(J0):
        low=2**(-j-1)
        idx=np.where((R>low)&(R<=2*low),1+(J0-j-1)*slices+np.clip(np.floor((R/low-1)*slices).astype(int),0,slices-1),idx)
    return s,dy,dx,idx,np.sum(u*P,1),np.sum(P*P,1),m
def optimizer(rad,M,sp=3,nsteps=22):
    D,f,K,mass,W0,W,gain=rad
    D=np.array(D,float)*2**-62
    f=np.array(f,float)*2**-24
    K=np.array(K,float)*2.**-160
    mass=np.array(mass,float)*2.**-56
    X=np.lib.stride_tricks.sliding_window_view(W,len(D))
    j=np.arange(len(D))
    step=max(1,round(M/18))
    g=np.arange(0,len(D),step)
    r=np.minimum(g+(step-1)/2,len(j)-1)
    W=np.add.reduceat(np.add.reduceat(X*mass[:,None]*mass,g,axis=1),g,axis=0)
    L=np.diag(W.sum(1))-W
    E=np.add.reduceat(D*f,g)
    D=np.add.reduceat(D,g)
    K=np.add.reduceat(K,g,axis=1)
    s,sa,sb,idx,c,p,m=sg(sp)
    n=K.shape[0]//2
    A=D[:,None]*s+K[idx,:].T*sa+K[n+idx,:].T*sb
    rows=np.arange(len(E))
    def calc(x,tail=False):
        if tail:
            Y=np.linalg.solve(np.diag(D+np.minimum(K[0],K[n]*.25))+L*.5,E*.5)
            Y=np.array([np.minimum(Y,x*.05),np.zeros_like(Y)]).T
        else:
            Y=np.zeros((len(E),2));best=-1e10
            for i in range(nsteps):
                V=L@Y
                q=V[:,0];v=V[:,1]
                B=np.sqrt(np.maximum(0,(E*E)[:,None]*s-4*(q*E)[:,None]*c+4*(q*q)[:,None]*p))
                H=x*x*A-2*x*(B+2*v[:,None]*m)
                idx=H.argmin(1)
                val=np.sum(H[rows,idx])-2*np.sum(V*Y)
                if val>best:best=val;besty=Y.copy()
                t=(E*c[idx]-2*q*p[idx])/np.maximum(1e-36,B[rows,idx])
                Y+=2/(i+2)*(x*np.array([t,-m[idx]]).T-Y)
            Y=besty
        return [[int(a)for a in np.round(np.interp(j,r,Y[:,i])*2**22)]for i in [0,1]]
    return calc
def geometry(s,J,out):
    assert J==J0 and s%slices==0
    print(s,J,slices,file=out)
    for j in range(J):
        for a in range(s+1):
            r=(1+A(a)/s)*2**(-j-1)
            for b in range(2*s+1):
                t=A(b)/(2*s)
                v=[-r/3,r*(1/A(6)-t/2),r*(1/A(6)+t/2)]
                P=[(a+1/A(3)).sin_pi()/pi for a in v]
                S=(r*r*(1/A(6)+t*t/2))
                d=S+(1/A(6)-r/3).min(0)
                m=(3*(1/A(3)).sin_pi()/pi-sum(P))/A(3).sqrt()
                L=[S,r*r*(1-t*t)/6,r*r*t*t/6,m.max(0),r/A(6).sqrt(),r*t/A(2).sqrt(),((P[1]+P[2]-2*P[0])/A(6).sqrt()).max(0),((P[2]-P[1])/A(2).sqrt()).max(0)]
                print(*[max(0,down(y,48))for y in L],file=out)
def write_case(out,l,r,M,eps,k=12,J=4,s=3,nsteps=22):
    rad=radial(l,r,M,eps)
    D,f,K,mass,W0,W,gain=rad
    calc=optimizer(rad,M,s,nsteps)
    H=conv(W0,mass)
    seq=[int(round(2**(16+i*4/k))) for i in range(-k//2,2*k+1)]
    assert k>0 and k%2==0 and seq[0]==2**14 and seq[-1]==2**24
    assert len(seq)>1 and seq[0]>0 and all(a<b for a,b in zip(seq,seq[1:]))
    print(len(f),len(seq)+1,file=out)
    w0=A(seq[0])/2**16
    loss=sum(A(t)/2**62*(A(a*a)/2**48-(A(abs(a))/2**24-w0*(A(2)/3).sqrt()).max(0)**2) for t,a in zip(D,f))
    assert gain>loss,(gain,loss)
    # Compare exact integer ratios before enclosing the largest.
    from fractions import Fraction
    m=max(Fraction(b,a) for a,b in zip(seq,seq[1:]))
    ratio=A(m.numerator)/m.denominator
    margin=gain*(ratio-1)**2/(4*ratio)
    for ii,(a,b) in enumerate(zip(D,f)):
        E=(a*b)>>34
        print(a>>10,E,*[v[ii]>>108 for v in K],file=out)
    for j,xs in enumerate(seq+[seq[-1]]):
        tail=j==len(seq)
        Y=calc(xs/2**16,tail)
        qr=[];energy=0
        for y in Y:
            T=conv(W0,[a*b for a,b in zip(mass,y)])
            q=[a*(b*c-d)for a,b,c,d in zip(mass,y,H,T)]
            qr.append([a>>130 for a in q])
            energy+=sum(a*b for a,b in zip(q,y))
        threshold=gain-A(energy)/2**203-(0 if tail else margin)
        print(xs,int(tail),down(threshold,48),file=out)
        print('\n'.join(f'{a} {b}' for a,b in zip(*qr)),file=out)
