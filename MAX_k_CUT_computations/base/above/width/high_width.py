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
    for j in range(1,min(10,N)+1):
        for deg,coef in graphs(j):
            if len(deg)==2 and 2<=j<=10: continue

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
def getdp(N):
    # Positive transitions for the Hermite coefficients of the exponential.
    rows=[]
    for j in range(1,2*N+1):
        terms=[]
        for l in range(1,min(j,N)+1):
            for q in range((j-l)%2,min(j-l,2*N-j+l)+1,2):
                terms.append((q,l,j-l,[(q+l-2*i,a(Q(2*l*comb(q,i)*comb(l,i)*fac(i),j*fac(l)))) for i in range(max(0,(q+l-2*N+j+1)//2),min(q,l)+1)]))
        rows.append(terms)
    return rows
def dptail(M,h,d):
    # Sum all charges of orders 11 through N, including both-vertex graphs.
    N=len(M)-1
    co=M.copy()
    co[1]*=d
    P=[[arb(0)]*(N+1) for _ in range(2*N+1)]
    P[0][0]=arb(1)
    for j,terms in enumerate(transitions,start=1):
        row=P[j]
        for q,l,prev,nexts in terms:
            p=co[l]*P[prev][q]
            for u,m in nexts:row[u]+=p*m
    return sum((h/sqrt2)**j*P[2*j][0] for j in range(11,N+1))/(2*h*h)

def profile(tl,th,V,N,h,d,b,mult,charges):
    t=ball(tl,th)
    lam=phi(t)/Phi(t)
    c=b-lam
    ymin=arb(10);ymax=arb(-10); norm=arb(0); M=[arb(0)]*(N+1)
    mmin=[arb(1000000)]*(N+1);mmax=[arb(-1000000)]*(N+1)
    tables=[]; low=[]; running=arb(100)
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
        # m_1 = lam - lambda(y)/sqrt(r)
        deriv=delta*yp/zeta+A/(2*r*zeta)
        assert deriv.is_finite()
        M[1]=max(M[1],deriv.abs_upper())
        H0,H1=arb(1),(x+y)/zeta
        m=lam-A/zeta
        mm=[A/zeta]; tnorm=lam*zeta/A-1
        for j in range(2,N+1):
            m=lam*m-A*H1/zeta
            M[j]=max(M[j],m.abs_upper())
            lo,hi=limits(m)
            if j<=10:tnorm=lam*tnorm-H1; mm.append(tnorm)
            mmin[j]=min(mmin[j],lo);mmax[j]=max(mmax[j],hi)
            H0,H1=H1,(x+y)/zeta*H1-(j-1)*H0/r
        tables.append((mm,index))
    J=min(10,N)
    W=[arb(1)]+[(-h/sqrt2)**i*a(Q(2,fac(i+2))) for i in range(1,J-1)]
    bern=berntable[J]
    # u outside disk ignored, exchange symmetry
    assert mmax[2]<0
    pos=mmax[2]*mmax[2]
    for j in range(3,J+1):
        pos-=max(arb(0), -(mmin[j]*mmax[j]).lower())*W[j-2].abs_upper()
    neg=arb(100)
    tiles=[]
    for data,index in tables:
        tiles.append(([w*x for w,x in zip(W,data[1:])],data[0]))
    for i,(data,index) in enumerate(tables):
        c=data[0]
        for q1 in range(min(index+1,i+1)):
            tile,c1=tiles[q1]
            coef=[(x*y).lower() for x,y in zip(tile,data[1:])]
            blow=min(sum(x*y for x,y in zip(coef,row)).lower() for row in bern)
            neg=min(neg,(blow*c*c1).lower())
    assert neg.is_finite() and pos.is_finite()
    v2=min(neg,pos.lower())
    len0=len(low)
    averaged=sum((2*len0-2*i-1)*x for i,x in enumerate(low))/(len0*len0)

    terms=[arb(1)]
    for pre,i in mult: terms.append(terms[pre]*M[i])
    vals=[arb(0),arb(0)]
    for index,coef,mode in charges: vals[mode]+=coef*terms[index]
    vals[0]+=dptail(M,h,d)
    e1=max(arb(0),v2)/4; vals[0]+=max(arb(0),-v2)/4
    f=(d*d*min(arb(0),ymin)/2).exp()
    F=(d*d*max(arb(0),ymax)/2).exp()
    return (Phi(tl).lower(),min(arb(1),Phi(th).upper()),norm,e1*f,vals[0]*F,averaged/2-vals[1]*F,F)
def lower(x):
    assert x.is_finite()
    return str(Q(int((x*10**10).lower().floor().unique_fmpz()),10**10))
def boxes(l,h):
    # Adjacent blocks of integers with endpoint ratio at most 1.02.
    start=l
    while start<=h:
        end=min(h,start+start//50)
        yield (start,end)
        start=end+1
def run(params):
    k0,k1,h,d,b,N,uk,mt=params
    global transitions,berntable
    transitions=getdp(N)
    berntable={j:[[a(Q(comb(t,i),comb(j-2,i))) for i in range(t+1)] for t in range(j-1)] for j in [10]}
    h,d,b=map(a,(h,d,b));start=time.monotonic()
    assert 0<h and 0<d and h*h+d*d<a("0.34")**2 and b<=3 and b>0 and N>=10 and uk>=1 and mt>=1
    mult,charges=prepare(N,h,d)
    V=[]
    for j in range(uk):
        maxidx=max(i for i in range(uk) if i*i+j*j<=uk*uk)
        for sign in (-1,1):
            u=sign*ball(d*j/uk,d*(j+1)/uk)
            V.append((u,1+u,(1+u).sqrt(),2*maxidx+1))
    klist=list(boxes(k0,k1))
    P={k:[arb(0)]*5 for k in klist}
    tl=a('7/20');th=a(14)
    R=h/(1-d)
    density=(a(Q(comb(2*N+2,N+1),4**(N+1)))/(1-R*R)).sqrt()*R**(N+1)/h**2
    for startx,endx,n in [(tl,a(1),130),(a(1),a(7),6*mt),(a(7),th,280)]:
        step=(endx-startx)/n
        for i in range(n):
            x0=startx+step*i;x1=startx+step*(i+1)
            l,u,norm,F2,F4,diag,M=profile(x0,x1,V,N,h,d,b,mult,charges)
            assert 0<l and l<=u and u<=1 and norm>=1
            S=u*u*norm
            for k,j in klist:
                W=P[k,j];wm=l**j;wp=u**k
                W[0]+=step*wm*F2
                W[1]+=step*wp*F4
                tailbound=max((S**k).upper(),(S**j).upper())-u**(2*j)
                W[2]+=step*M*density*max(arb(0),tailbound.upper()).sqrt()
                W[3]+=step*min((wm*diag).lower(),(wp*diag).lower())
                W[4]+=step*(1-wm)
    answer=[]
    for k,j in klist:
        L=Phi(tl)
        tail=100*(2*L**(a(k)/2+1)/(k*phi(tl))+2*(j*Phi(-th)).sqrt()/th)
        mu=tl+P[k,j][4]+j*phi(th)
        V2,V4,VT,VD,_=P[k,j]
        A=2*(k-1)**2/mu*(V2-V4-VT-tail)
        D=2*k/mu*(VD-tail)
        assert A>0 and D>0 and mu>0
        answer.append(dict(lo=k,hi=j,K=lower(A),D=lower(D),product=lower(h*A)))
    mn=lambda key:min(Q(rec[key]) for rec in answer)
    print(k0,k1,'K',float(mn('K')),'hK',float(mn('product')),'D',float(mn('D')),'time',round(time.monotonic()-start,1),flush=True)
    return dict(params=params,certs=answer)
def main(target):
    target=Path(target)
    target.mkdir(parents=True,exist_ok=True)
    allparams=[
        [92,220,'.30','.09','1.12',13,10,360],
        [221,600,'.27','.06','1.31',14,8,360],
        [601,1900,'.25','.04','1.48',15,6,360],
        [1901,6500,'.23','.025','1.67',16,5,360],
        [6501,25000,'.22','.012','1.86',17,4,360],
        [25001,100000,'.20','.01','2.02',18,3,360],
        [100001,400000,'.185','.01','2.16',19,3,360],
        [400001,1000000,'.18','.01','2.31',21,3,360]
    ]
    for params in allparams:
        result=run(params)
        (target/('range-%d.json'%params[0])).write_text(json.dumps(result,indent=2))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    main(*sys.argv[1:])

