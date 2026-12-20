"""Validated Gaussian integrals for the anchored normal-coordinate estimate."""
from gates import *
from tgram import Ugrams
@lru_cache(None)
def raw_data(path):
    return read(path)
@lru_cache(None)
def weighted_moments(path,key):
    doc=raw_data(path)
    if key.startswith('bin'):w=doc['raw_bins'][key[3:]]
    elif ',' in key:w=doc['mass_profiles'][key]
    else:w=doc[key]
    return {tuple(map(int,k.split(','))):ar(v) for k,v in w.items()}
@lru_cache(None)
def planeblock(path,key,p):
    W=weighted_moments(path,key)
    B=op.plane_indices(13,p)
    R={}
    for i,(b,c) in enumerate(B):
        for d,e in B[i:]:
            x=sum(u*v*W[j,k] for j,u in op.prod(b,d) for k,v in op.prod(c,e))
            y=x/arb(fac(b)*fac(c)*fac(d)*fac(e)).sqrt()
            R[b,c,d,e]=R[d,e,b,c]=y
    return R
@lru_cache(None)
def binblock(path,level,sign,par):
    B=[(a,b,c) for a,b,c in op.keys(13) if (-1)**(a+c+1)==sign]
    I=[j for j,(a,b,c) in enumerate(B) if a and a%2==par]
    s=B[I[0]][2]%2
    W=[planeblock(path,'bin'+str(k),s) for k in range(33)]
    U=Ugrams(level)
    J=arb_mat(len(I),len(I))
    for i,h in enumerate(I):
        a,b,c=B[h]
        for j,l in enumerate(I[i:],i):
            d,e,f=B[l]
            v=sum(L[b,c,e,f]*t for L,t in zip(W,U[a,d]))
            J[i,j]=J[j,i]=v
    T=arb_mat(len(I),len(B))
    for i,h in enumerate(I):
        a,b,c=B[h];T[i,h]=1
        if par==0:T[i,B.index((0,b,c))]=-op.He(a)[0]/arb(fac(a)).sqrt()
    return T.transpose()*J.inv()*T
@lru_cache(None)
def Fblock(path,key,sign):
    B=[(a,b,c) for a,b,c in op.keys(N) if (-1)**(a+c+1)==sign]
    F=arb_mat(len(B),len(B))
    idx={t:j for j,t in enumerate(B)}
    for a in range(14):
        p=(a+int(sign==1))%2
        E=op.plane_indices(N-a,p)
        if not E: continue
        W=planeblock(path,'pure' if a else key,p)
        J=arb_mat([[W[b,c,d,e] for d,e in E] for b,c in E]).inv()
        sf=ar('3/5')**a
        for i,(b,c) in enumerate(E):
            for j,(d,e) in enumerate(E):
                F[idx[a,b,c],idx[a,d,e]]=sf*J[i,j]
    return F
@lru_cache(None)
def mixblock(path,p,t,sign,h=Q(0)):
    assert h==0
    F=Fblock(path,str(100*p)+','+str(100*t),sign)
    n0=len(op.plane_indices(13,int(sign==1)))
    A=F*ar(1-p)
    for i in range(n0):
        for j in range(n0):
            A[i,j]=F[i,j]
    return A+binblock(path,t,sign,0)*ar(p*(1+h))+binblock(path,t,sign,1)*ar(p*(1-h))
