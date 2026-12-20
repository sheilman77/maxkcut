"""Directed Gaussian assignment width bound from Hermite power series."""
from flint import arb, ctx
from fractions import Fraction as Q
from math import factorial as fac, comb, prod
from pathlib import Path
import json, sys,time
ctx.prec=128
def a(x):
    if isinstance(x, arb): return x
    y=Q(x)
    return arb(y.numerator)/y.denominator
def ball(l,h):
    return ((l+h)/2)+arb(0,((h-l)/2).upper())
def part(n,m,p=1):
    if n==m==0:yield ()
    elif m>0 and n>=m*p:
        for i in range(p,n//m+1):
            for tail in part(n-i,m-1,i):yield tail+(i,)
def pairing(deg):
    d=sum(deg)//2
    co=[1]
    for x in deg:
        c=[fac(x)//(fac(x-2*r)*2**r*fac(r))*(-1)**r for r in range(x//2+1)]
        u=[0]*(len(c)+len(co)-1)
        for i,b in enumerate(co):
            for j,v in enumerate(c):u[i+j]+=v*b
        co=u
    return sum(v*(fac(2*(d-r))//(2**(d-r)*fac(d-r))) for r,v in enumerate(co))
def graphs(d):
    for m in range(2,2*d+1):
        for deg in part(2*d,m):
            if max(deg)>d:continue
            q=prod(fac(deg.count(i))*fac(i)**deg.count(i) for i in set(deg))
            extra=max(0,3*(d-2*(m-1)),d-deg.count(1)-2*deg.count(2))
            coef=a(Q(pairing(deg),q))*arb(2)**a(Q(-extra,6))
            yield deg,coef
def prepare(N,h,d):
    # Trie with all scalar graph charges absorbed. Degree d hereafter called j.
    nums={():0}; mult=[];charges=[]
    def insert(deg):
        if deg not in nums:
            pre=insert(deg[:-1]);nums[deg]=len(nums);mult.append((pre,deg[-1]))
        return nums[deg]
    for j in range(1,N+1):
        for deg,coef in graphs(j):
            if deg in ((2,2),(3,3)): continue
            if len(deg)==2 and j%2==0: continue
            r=deg.count(1)
            if r>=2: coeff=coef*h**j*d**(r-2)
            else: coeff=coef*h**(j-2)*d**r
            charges.append((insert(deg),coeff.upper(),int(r>=2)))
    return mult,charges
sqrt2=arb(2).sqrt()
root=(2*arb.pi()).sqrt()
def phi(x):return (-x*x/2).exp()/root
def Phi(x):return (-x/sqrt2).erfc()/2
def limits(x):
    assert x.is_finite()
    return x.lower(),x.upper()
def profile(tl,th,V,N,h,d,b,mult,charges,refined):
    t=ball(tl,th)
    lam=phi(t)/Phi(t)
    c=b-lam
    ymin=arb(10);ymax=arb(-10); norm=arb(0); M=[arb(0)]*(N+1)
    mmin=[arb(1000000)]*(N+1);mmax=[arb(-1000000)]*(N+1)
    tables=[]; low=[]; running=arb(100); avg=arb(0)
    for u,r,zeta,index in V:
        y=(t+c*u)/zeta
        A=phi(y)/Phi(y); delta=A*(A+y)
        yp=(c*zeta-y/2)/r; ypp=(a('3/4')*y-c*zeta)/r**2
        lo,hi=limits(A*ypp-delta*yp*yp)
        ymin=min(ymin,lo); ymax=max(ymax,hi)
        running=min(running,lo)
        if len(tables)%2==1:low.append(running)
        x=lam*zeta
        cap=(x*x).exp()*Phi(y-x)/Phi(y)**2
        assert cap.is_finite()
        norm=max(norm,cap.upper())
        # m_1/sqrt(r) = lam - lambda(y)/sqrt(r)
        deriv=delta*yp/zeta+A/(2*r*zeta)
        assert deriv.is_finite()
        M[1]=max(M[1],deriv.abs_upper())
        H0,H1=arb(1),(x+y)/zeta
        m=lam-A/zeta
        mm=[]
        for j in range(2,N+1):
            m=lam*m-A*H1/zeta
            M[j]=max(M[j],m.abs_upper())
            lo,hi=limits(m)
            if j<=4:mm.append(m)
            mmin[j]=min(mmin[j],lo);mmax[j]=max(mmax[j],hi)
            H0,H1=H1,(x+y)/zeta*H1-(j-1)*H0/r
        tables.append((mm,index))
    # Sorted by increasing distance from zero, with signs alternating.
    tracks=[];lo2=arb(100);hi3=arb(0);lo4=arb(100)
    for (x2,x3,x4),_ in tables:
        lo2=min(lo2,x2.abs_lower());hi3=max(hi3,x3.abs_upper());lo4=min(lo4,x4.abs_lower())
        tracks.append((lo2,hi3,lo4))
    v2,v3,v4=arb(100),arb(0),arb(100)
    for (x2,x3,x4),index in tables:
        lo2,hi3,lo4=tracks[index]
        v2=min(v2,(lo2*x2.abs_lower()).lower())
        v3=max(v3,(hi3*x3.abs_upper()).upper())
        v4=min(v4,(lo4*x4.abs_lower()).lower())
    len0=len(low)
    averaged=sum((2*len0-2*i-1)*x for i,x in enumerate(low))/(len0*len0)
    if not refined:averaged=ymin
    terms=[arb(1)]
    for pre,i in mult: terms.append(terms[pre]*M[i])
    vals=[arb(0),arb(0)]
    for index,coef,mode in charges: vals[mode]+=coef*terms[index]
    for j in range(4,N+1,2):
        vals[0]+=max(-mmin[j]*mmax[j],arb(0))*h**(j-2)/(2**(j//2)*fac(j))
    assert mmax[2]<0
    e1=v2/4
    e3=v3*h/12
    e4=v4*h*h/48 if mmax[4]<0 or mmin[4]>0 else arb(0)
    vals[0]+=max(-mmin[3]*mmax[3],arb(0))*h/(12*sqrt2)
    f=(d*d*min(arb(0),ymin)/2).exp()
    F=(d*d*max(arb(0),ymax)/2).exp()
    return (Phi(tl).lower(),Phi(th).upper(),norm,e1*f,e3*F,vals[0]*F,averaged/2-vals[1]*F,F,e4*f)
def lower(x):return str(Q(int((x*10**10).lower().floor().unique_fmpz()),10**10))
def run(h,d,b,N=11,npt=1000,uk=9,refined=True):
    h,d,b=map(a,(h,d,b));start=time.monotonic()
    assert 0<h and 0<d and h*h+d*d<a("0.34")**2 and b<=1 and b>0 and N>=4 and uk>=1 and npt>=1
    mult,charges=prepare(N,h,d)
    V=[]
    for j in range(uk):
        maxidx=max(i for i in range(uk) if i*i+j*j<=uk*uk)
        for sign in (-1,1):
            u=sign*ball(d*j/uk,d*(j+1)/uk)
            V.append((u,1+u,(1+u).sqrt(),2*maxidx+1))
    klist=list(range(51,92))
    P={k:[arb(0)]*7 for k in klist}
    tl=a('7/20');th=a(10)
    R=h/(1-d)
    density=(a(Q(comb(2*N+2,N+1),4**(N+1)))/(1-R*R)).sqrt()*R**(N+1)/h**2
    for i in range(npt):
        x0=tl+(th-tl)*i/npt;x1=tl+(th-tl)*(i+1)/npt
        l,u,norm,F2,F3,F4,diag,M,credit=profile(x0,x1,V,N,h,d,b,mult,charges,refined)
        for k in klist:
            W=P[k];wm=l**k;wp=u**k
            W[0]+=wm*F2;W[1]+=wp*F3;W[2]+=wp*F4
            W[3]+=wp*M*density*max(arb(0),(norm**k-1).upper()).sqrt()
            W[4]+=min((wm*diag).lower(),(wp*diag).lower())
            W[5]+=wm
            W[6]+=wm*credit
    answer={}
    for k in klist:
        n=k-1
        L=Phi(tl)
        tail=3*(2*L**(a(k)/2+1)/(k*phi(tl))+2*(k*Phi(-th)).sqrt()/th)
        mu=tl+(1-P[k][5]/npt)*(th-tl)+k*phi(th)
        # integrate 1-Phi^k to get mu upper
        # The left endpoints give an upper sum.
        
        factors=[v*(th-tl)/npt for v in P[k]]
        V2,V3,V4,VT,VD,_,VC=factors
        A=2*n*n/mu*(V2-V4-VT-tail)
        B=2*n*n/mu*V3
        C=2*n*n/mu*VC
        D=2*k/mu*(VD-tail)
        assert A-B/sqrt2>0 and D>0 and B>sqrt2*C and C>=0
        answer[k]=dict(A=lower(A),B=lower(-B),C=lower(C),D=lower(D),minus_mu_upper=lower(-mu))
        if k in (51,70,90,91):
            print(k,'A',round(float(A),6),'B',round(float(B),6),'D',round(float(D),6),'base',round(float((A-B/sqrt2+C/2)*h),6),'tail',float(2*n*n/mu*VT),float(2*n*n/mu*tail),flush=True)
    print('wall',time.monotonic()-start,flush=True)
    return answer

def replay(target, prior=None):
    target=Path(target)
    target.mkdir(parents=True,exist_ok=True)
    for refined, pairs, npt, uk in [
        (False,[('.32',f'.0{j}') for j in [5]],6400,15),
        (True,[('.30','.10'),('.28','.13')
            ],5300,18)
    ]:
        for h,d in pairs:
            path=Path('refined' if refined else 'certified')/(
                f'h{h}-d{d}.json' if refined else f'd{d}.json')
            print('Computing',path,flush=True)
            vals=run(h,d,'1',12,npt,uk,refined)
            result=dict(parameters=[h,d,'1','12',str(npt),str(uk)],coeffs=vals)
            if prior:
                old=json.loads((Path(prior)/path).read_text())
                assert old['parameters']==result['parameters']
                assert all(old['coeffs'][str(k)]==vals[k] for k in range(51,92))
            dest=target/path
            dest.parent.mkdir(parents=True,exist_ok=True)
            dest.write_text(json.dumps(result,indent=2))
            print('Saved',dest,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without Python optimization.')
    replay(*sys.argv[1:])
