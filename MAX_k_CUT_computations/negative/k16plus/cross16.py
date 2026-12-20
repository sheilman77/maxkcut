"""Signed interpolation error in the good score, 16 through 50 labels.
Uses Part III's polynomial, but projects the full interval of theta weights.
"""
import sys
from pathlib import Path
if len(sys.argv) != 2:
    raise SystemExit(f"Usage: {Path(sys.argv[0]).name} ROOT  (directory containing big, above and mid)")
root = Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root/'big'))
from cross import *

def moments(N,kmin,kmax,n=136):
    assert N<=11 and 16<=kmin<=kmax<=91
    # base integral I_{m,0} from -15 to 15; Bernstein ellipse radius 2 on unit intervals.
    pi=R.pi();phi0=1/(2*pi).sqrt();sqrt2=R(2).sqrt()
    w=ar(3)/8
    assert phi0*(w*w/2).exp()<1
    assert 1+w*phi0*(w*w/2).exp()<ar(6)/5
    err=30*8*(ar(6)/5)**91/2**(2*n)+2*phi0*(-ar(225)/2).exp()/15
    assert err<ar('1e-49')
    rule=[R.legendre_p_root(n,j,weight=True)for j in range(n)]
    I={k:{(m,0):R(0) for m in range(1,N+2)}for k in range(kmin,kmax+1)}
    for i in range(-15,15):
        for y,w in rule:
            t=(2*i+1+y)/2
            P=(-t/sqrt2).erfc()/2;phi=phi0*(-t*t/2).exp()
            assert P>0 and phi>0
            val=w*P**kmin/2
            L=phi/P
            for m in range(1,N+2):
                val*=L
                b=val
                for k in range(kmin,kmax+1):
                    I[k][m,0]+=b
                    b*=P
    for k,U in I.items():
        for m in range(1,N+2):
            U[m,0]+=R(0,err)
        for j in range(1,N+1):
            for m in range(1,N+2-j):
                U[m,j]=((j-1)*U.get((m,j-2),R(0))+(k-m)*U[m+1,j-1])/m
    return I


def delta_coef(k,coeff,N):
    out={}
    for (b,p),x in coeff.items():
        j=b+sum(p)
        exps={j+2*i-3:Q(2,(k-1)**(j+2*i-3))*Q(prod(j+2*l for l in range(i)),2**i*fac(i))
              for i in range((N-j)//2+1) if j+2*i>=3}
        total=sum(exps.values())
        weighted=sum(w*z for z,w in exps.items())
        assert total>0
        out[b,p]=x*ib(-weighted/(2*total),Q(0))
    return out

def tail(k,N):
    t=ar(N)/(5*k);r=ar(1)/(k-1)
    root=R(k).sqrt()
    ratio=ar(13)/10*r/t.sqrt()
    assert 10<=N+1 and ratio<1
    return ((N-2)/root*R(N+1).sqrt()*r**(N-2)*t.sqrt()**(-N)*(1-t*t)**(-ar(k)/4)*(t*5*k/(2+2*t)).exp()/(1-ratio))

def ib(a,b):
    assert a<=b
    return ar(a).union(ar(b))

def range_bound(k,N,C,cap=Q(78,100)):
    M,U,Rmax=(Q("5.62"),Q("6.13"),2*k+39) if k<18 else (Q("6.10"),Q(7),2*k+36)
    rem=tail(k,N)
    assert rem.is_finite()
    cap=ar(cap)
    nxt=[(Q(0),M,-U,M,0)]
    leaves=pruned=deepest=0
    hit=R(0)
    while nxt:
        a,b,c,d,dep=nxt.pop()
        deepest=max(dep,deepest)
        if c>b:
            pruned+=1;continue
        d=min(b,d)
        L=max(Q(0),a+c,-b-d)**2/(k-2)
        H=Rmax-a*a-max(Q(0),c,-d)**2
        if H<L:
            pruned+=1;continue
        edge=U
        W=ib(L,H)
        u=ib(a,b);v=ib(c,d)
        hp={1:R(1)}
        pw={};u0=R(1);v0=R(1)
        e=ar(edge);m=ar(max(edge,b));z=ar(b)
        for j in range(1,N):
            u0*=u;v0*=v
            hp[j+1]=u*hp[j]+v0
            if j==1:continue
            if j==2:factor=R(1)
            elif j%2:factor=(-powr(e,j-2)).union(powr(z,j-2))
            else:factor=R(0).union(powr(m,j-2))
            pw[j]=u0+v0+factor*W
        val=rem
        for (l,p),x in C.items():
            q=x*hp[l]
            for j in p:q*=pw[j]
            val+=q
        assert val.is_finite()
        if val<cap:
            leaves+=1
            if val.upper()>hit:hit=val.upper()
            continue
        if dep>=52:
            raise ValueError((k,a,b,c,d,L,H,dep,val,leaves))
        if b-a>d-c:
            mid=(a+b)/2
            nxt.extend([(a,mid,c,d,dep+1),(mid,b,c,d,dep+1)])
        else:
            mid=(c+d)/2
            nxt.extend([(a,b,c,mid,dep+1),(a,b,mid,d,dep+1)])
    return dict(k=k,N=N,pruned=pruned,leaves=leaves,depth=deepest,
                incl_tail=upper(hit),tail=upper(rem,12))


if __name__=='__main__':
    if not __debug__:raise RuntimeError("Do not turn off assertions")
    N=10
    kmin,kmax=16,50
    U=moments(N,kmin,kmax)
    S=0
    for k in range(kmin,kmax+1):
        c=coeffs(k,U[k],N)
        o=range_bound(k,N,delta_coef(k,c,N),Q('1.85'))
        S+=o['leaves']
        print(o,flush=True)
    print('Total leaves',S)
