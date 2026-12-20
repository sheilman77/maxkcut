from spec import *
from angular import grid,slices,J0,nodes,corner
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
    z,K0,W0,W,_=grid(M)
    x,vw,h,delta,tau,goal=start(l,r,False)
    rem=outside(l,r,vw,h,z[-1],z[0])
    gain=goal-delta*rem
    mass=[];D=[];f=[]
    for a,b in zip(z[1:],z[:-1]):
        Z=a.union(b)
        y=Z*x.sqrt()
        F=1+boost*(-rate*y*y).exp()
        p=P(y.mid())+dP(y)*(y-y.mid())
        om=y*(y*y/2).exp()/p
        d=(delta+tau*(1-1/F))*om
        v=down(l/r*((-a*a/(2*l)).exp()-(-b*b/(2*l)).exp()),56)
        mass.append(v)
        zz=A(v)/2**56*d
        D.append(down(zz,52))
        g=cpoly(Z*Z,vw)-h*(x*Z*Z/2).exp()
        e=g*delta*((-a*a/(2*l)).exp()-(-b*b/(2*l)).exp())*l/x*((1/l-1/x)*Z*Z/2).exp()
        f.append((down(e,52),up(e,52)))
    K=[[a*b for a,b in zip(mass,conv(kk,mass))] for kk in K0]
    assert gain>0 and min(mass)>0 and min(D)>0 and min(min(v) for v in K)>=0
    if prt:print('rho',float(l),float(r),'const',float(goal),'cost',float(rem*delta),'gain',float(gain),flush=True)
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
    return s,dy,dx,idx,np.sum(u*P,1),np.sum(P*P,1),m,-np.sqrt(1.5)*u[:,0],(u[:,2]-u[:,1])/np.sqrt(2),-np.sqrt(1.5)*P[:,0],(P[:,2]-P[:,1])/np.sqrt(2)
def optimizer(rad,M,sp=3,nsteps=22):
    D,f,K,mass,W0,W,gain=rad
    D=np.array(D,float)*2**-52
    f=np.mean(np.array(f,float),axis=1)*2**-52/D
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
    s,sa,sb,idx,c,p,m,ax,ay,bx,by=sg(sp)
    n=K.shape[0]//2
    A=D[:,None]*s+K[idx,:].T*sa+K[n+idx,:].T*sb
    rows=np.arange(len(E))
    def calc(x,tail=False,sign=0):
        if tail:
            Y=np.linalg.solve(np.diag(D+np.minimum(K[0],K[n]*.25))+L*.5,E*.5)
            Y=np.array([np.minimum(Y,x*.05),np.zeros_like(Y)]).T
        else:
            Y=np.zeros((len(E),2));best=-1e10
            for i in range(nsteps):
                V=L@Y
                q=V[:,0];v=V[:,1]
                B=np.sqrt(np.maximum(0,(E*E)[:,None]*s-4*(q*E)[:,None]*c+4*(q*q)[:,None]*p))
                if sign:
                    U=E[:,None]*ax-2*q[:,None]*bx
                    Z=E[:,None]*ay-2*q[:,None]*by
                    wrong=sign*U*(U*U-3*Z*Z)>0
                    den=np.maximum(1e-30,B)
                    y0=np.where(wrong,np.sign(U)*np.where(np.sqrt(3)*np.abs(U)>np.abs(Z),np.sqrt(.75),0),U/den)
                    y1=np.where(wrong,np.sign(Z)*np.where(np.sqrt(3)*np.abs(U)>np.abs(Z),.5,1),Z/den)
                    B=U*y0+Z*y1
                H=x*x*A-2*x*(B+2*v[:,None]*m)
                idx=H.argmin(1)
                val=np.sum(H[rows,idx])-2*np.sum(V*Y)
                if val>best:best=val;besty=Y.copy()
                t=(E*c[idx]-2*q*p[idx])/np.maximum(1e-36,B[rows,idx])
                if sign:t=(bx[idx]*y0[rows,idx]+by[idx]*y1[rows,idx])
                Y+=2/(i+2)*(x*np.array([t,-m[idx]]).T-Y)
            Y=besty
        return [[int(a)for a in np.round(np.interp(j,r,Y[:,i])*2**22)]for i in [0,1]]
    return calc
def geometry(s,J,out):
    assert J==J0
    print(s,J,file=out)
    for row in nodes(s,J)[1]:print(*row,file=out)
def write_case(out,l,r,M,eps,k=12,J=4,s=3,nsteps=22,ss=12):
    rad=radial(l,r,M,eps)
    D,f,K,mass,W0,W,gain=rad
    calc=optimizer(rad,M,s,nsteps)
    H=conv(W0,mass)
    seq=[int(round(2**(15+i*4/k))) for i in range(-k//2,2*k+1)]
    assert k>0 and k%2==0 and seq[0]==2**13 and seq[-1]==2**23
    assert len(seq)>1 and seq[0]>0 and all(a<b for a,b in zip(seq,seq[1:]))
    print(len(f),len(seq)+1,file=out)
    w0=A(seq[0])/2**16
    loss=sum(2*w0*(A(2)/3).sqrt()*max(abs(u),abs(v))/2**52 for u,v in f)
    assert gain>loss,(gain,loss)
    # Compare exact integer ratios before enclosing the largest.
    from fractions import Fraction
    m=max(Fraction(b,a) for a,b in zip(seq,seq[1:]))
    ratio=A(m.numerator)/m.denominator
    margin=gain*(ratio-1)**2/(4*ratio)
    corn=corner(ss,J,mass,grid(M)[4])
    for ii,(a,b) in enumerate(zip(D,f)):

        print(a,*b,K[0][ii]>>108,K[len(K)//2][ii]>>108,*corn[ii],file=out)
    for j,xs in enumerate(seq+[seq[-1]]):
        tail=j==len(seq)
        signs=(-1,1)if not tail and .26<=xs/2**16<=1.26 else (0,)
        print(len(signs),file=out)
        for sign in signs:
            Y=calc(xs/2**16,tail,sign)
            qr=[];energy=0
            for y in Y:
                T=conv(W0,[a*b for a,b in zip(mass,y)])
                q=[a*(b*c-d)for a,b,c,d in zip(mass,y,H,T)]
                qr.append([a>>130 for a in q])
                energy+=sum(a*b for a,b in zip(q,y))
            threshold=gain-A(energy)/2**203-(0 if tail else margin)
            print(xs,int(tail),down(threshold,48),file=out)
            print('\n'.join(f'{a} {b}' for a,b in zip(*qr)),file=out)
