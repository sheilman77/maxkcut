"""Directed Gaussian assignment width bound from Hermite power series."""
from flint import arb, ctx, arb_mat
from fractions import Fraction as Q
from math import factorial as fac, comb, prod
from pathlib import Path
from functools import cache
import csv
import json, sys,time
ctx.prec=96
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
@cache
def tightened(deg,j):
    base=arb(2)**a(Q(-max(0,3*(j-2*(len(deg)-1)),j-deg.count(1)-2*deg.count(2)),6))
    p=[x-2 for x in deg if x>=3]
    if not p:return base
    S=sum(p)
    return min(base.upper(), (a(Q(prod(v**v for v in p),S**S))).sqrt().sqrt().upper())

def graphs(d,enhanced):
    for m in range(2,2*d+1):
        for deg in part(2*d,m):
            if max(deg)>d:continue
            q=prod(fac(deg.count(i))*fac(i)**deg.count(i) for i in set(deg))
            extra=max(0,3*(d-2*(m-1)),d-deg.count(1)-2*deg.count(2))
            coef=a(Q(pairing(deg),q))*arb(2)**a(Q(-extra,6))
            if enhanced and len(deg)>=4:
                coef=a(Q(pairing(deg),q))*tightened(deg,d)
                if enhanced==2 and min(deg)>=2 and len(deg)==4 and d>=5:
                    coef=a(Q(pairing(deg),q))*capacity4(d)
            yield deg,coef
def capacity4(j):
    return (a('2/27')).sqrt()/sqrt2**(j-5)

def prepare(N,h,d,enhanced,k):
    # Trie with all scalar graph charges absorbed. Degree d hereafter called j.
    nums={():0}; mult=[];charges=[]
    def insert(deg):
        if deg not in nums:
            pre=insert(deg[:-1]);nums[deg]=len(nums);mult.append((pre,deg[-1]))
        return nums[deg]
    for j in range(1,N+1):
        for deg,coef in graphs(j,enhanced):
            if len(deg)>k:continue
            if j>=5 and len(deg)==2:
                if j%2:charges.append((insert(deg),(h**(j-2)/(2*fac(j)*sqrt2**(j-3))).upper(),-1))
                continue
            if j>=6 and (len(deg)!=3 or min(deg)==1 or j>=9):
                r=deg.count(1)
                count=Q(pairing(deg),prod(fac(deg.count(i))*fac(i)**deg.count(i) for i in set(deg)))
                coef2=a(count*Q(fac(k-r),fac(k-len(deg))*2**j*fac(j)))*h**(2*j-4)*d**(2*r)
                charges.append((insert(deg),coef2.upper(),j))
                continue
            if deg==(4,2,2):continue
            if deg in ((2,2),(3,3),(2,2,2)):continue
            if enhanced and deg==(2,2,2,2):
                charges.append((insert(deg),(h*h/8).upper(),-2))
                continue
            if min(deg)>=2 and len(deg)==3:
                count=Q(pairing(deg),prod(fac(deg.count(i))*fac(i)**deg.count(i) for i in set(deg)))
                coef=a(count)/sqrt2**(j-4)
                charges.append((insert(deg),(coef*h**(j-2)).upper(),3))
                continue
            if len(deg)==2 and j%2==0: continue
            r=deg.count(1)
            if r>=2: coeff=coef*h**j*d**(r-2)
            else: coeff=coef*h**(j-2)*d**r
            mode=1 if r>=2 else 4 if r==0 and len(deg)>=4 else 0
            if mode==4 and enhanced and not tightened(deg,j)>=arb(2)**a(Q(3-j,2)):mode=0
            if mode==4:assert j>=4 and max(0,3*(j-6),j-2*deg.count(2))<=3*(j-3)
            if enhanced==2 and min(deg)>=2 and len(deg)==4 and j>=5:
                mode=5
            charges.append((insert(deg),coeff.upper(),mode))
    return mult,charges
sqrt2=arb(2).sqrt()
root=(2*arb.pi()).sqrt()
def phi(x):return (-x*x/2).exp()/root
def Phi(x):return (-x/sqrt2).erfc()/2
def limits(x):
    assert x.is_finite()
    return x.lower(),x.upper()
def profile(tl,th,V,N,h,d,b,mult,charges):
    t=ball(tl,th)
    lam=phi(t)/Phi(t)
    c=b-lam
    ymin=arb(10);ymax=arb(-10); norm=arb(0); M=[arb(0)]*(N+1)
    mmin=[arb(1000000)]*(N+1);mmax=[arb(-1000000)]*(N+1)
    raw=[];tables=[]; low=[]; running=[arb(100),arb(100)]
    trihi=arb(0)
    for u,r,zeta,index,uc,rc,zc,w,damp,d0 in V:
        y=(t+c*u)/zeta
        A=phi(y)/Phi(y); delta=A*(A+y)
        yp=(c*zeta-y/2)/r; ypp=(a('3/4')*y-c*zeta)/r**2
        lo,hi=limits(A*ypp-delta*yp*yp)
        yc=(t+c*uc)/zc;ac=phi(yc)/Phi(yc); bc=ac*(ac+yc)
        ypc=(c*zc-yc/2)/rc; yppc=(3*yc/4-c*zc)/rc**2
        yppp=(9*c*zeta/4-15*y/8)/r**3
        third=A*yppp-3*delta*yp*ypp-(A-delta*(2*A+y))*yp**3
        lo=max(lo,(ac*yppc-bc*ypc**2+third*w).lower())
        raw.append(lo)
        ymin=min(ymin,lo); ymax=max(ymax,hi)
        j0=len(tables)%2
        running[j0]=min(running[j0],lo)
        if j0==1:low.append(tuple(running))
        x=lam*zeta
        cap=(x*x).exp()*Phi(y-x)/Phi(y)**2
        assert cap.is_finite()
        norm=max(norm,cap.upper())
        # m_1 = lam - lambda(y)/sqrt(r)
        deriv=delta*yp/zeta+A/(2*r*zeta)
        assert deriv.is_finite()
        M[1]=max(M[1],deriv.abs_upper())
        def moments(u,r,zeta,y,A,N):
            H0,H1=arb(1),(lam*zeta+y)/zeta
            m=[arb(1),lam-A/zeta]
            for j in range(2,N+1):
                m.append(lam*m[-1]-A*H1/zeta)
                H0,H1=H1,(lam*zeta+y)/zeta*H1-(j-1)*H0/r
            return m
        v=moments(u,r,zeta,y,A,N+2)
        vv=moments(uc,rc,zc,yc,ac,N)
        mm=[]
        for j in range(2,N+1):
            deriv=(v[j+2]-v[j]*v[2])/2-b*(v[j+1]-v[j]*v[1])
            m=v[j].intersection(vv[j]+w*deriv)
            M[j]=max(M[j],(damp*m).abs_upper())
            lo,hi=limits(m)
            if j==2:
                trihi=max(trihi,(-m*d0).upper())
            if j<=4:mm.append(m)
            mmin[j]=min(mmin[j],lo);mmax[j]=max(mmax[j],hi)
        tables.append((mm,index))
    # Sorted by increasing distance from zero, with signs alternating.
    tracks=[];lo2=arb(100);hi3=arb(0);lo4=arb(100)
    for (x2,x3,x4),_ in tables:
        lo2=min(lo2,x2.abs_lower());hi3=max(hi3,x3.abs_upper());lo4=min(lo4,x4.abs_lower())
        tracks.append((lo2,hi3,lo4))
    v2,v3,v4=arb(100),arb(100),arb(100)
    vals=[(x2.abs_lower(),x3.abs_upper()*h/(3*sqrt2),x3.abs_upper()) for (x2,x3,x4),index in tables]
    for i,((x2,x3,x4),index) in enumerate(tables):
        lo2,hi3,lo4=tracks[index]
        v4=min(v4,(lo4*x4.abs_lower()).lower())
    v2=v3=arb(0)
    terms=[arb(1)]
    for pre,i in mult: terms.append(terms[pre]*M[i])
    vals=[arb(0)]*(N+3)
    for index,coef,mode in charges:
        if mode>=6:vals[mode]+=coef*terms[index]**2
        else:vals[mode]+=coef*terms[index]
    vals[0]+=sum(v.sqrt() for v in vals[6:N+1])
    vals[2]=M[2]**3*h/6
    vals=[v*a('0.2').exp() for v in vals]
    vals[2]=min(vals[2].upper(), (trihi**3*a('.1').exp()*h/6).upper())
    for j in range(4,N+1):
        vals[0]+=max((-mmin[j]*mmax[j]).upper(),arb(0))*h**(j-2)/(sqrt2**j*fac(j))
    assert mmax[2]<0
    e1=v2/4
    e3=max(arb(0),(v2-v3).upper())*sqrt2/4
    e4=v4*h*h/48 if mmax[4]<0 or mmin[4]>0 else arb(0)
    vals[0]+=max((-mmin[3]*mmax[3]).upper(),arb(0))*h/(12*sqrt2)
    f=(d*d*min(arb(0),ymin)/2).exp()
    F=(d*d*max(arb(0),ymax)/2).exp()
    # Signed lower integral for (4,2,2).
    md=mmin[4]
    prod4=md*(mmax[2] if md>0 else mmin[2])**2
    sig4=prod4*(f if prod4>0 else F)
    return (raw,[x2.abs_lower() for (x2,x3,x4),_ in tables],[x3.abs_upper() for (x2,x3,x4),_ in tables],f),(Phi(tl).lower(),Phi(th).upper(),norm,e1*f,e3*F,vals[0]*F,-vals[1]*F,F,e4*f,vals[2]*F,vals[3]*F,vals[4]*F,-vals[1]*F,vals[5]*F,sig4,vals[-1]*F,vals[-2]*F)
def lower(x):return str(Q(int((x*10**10).lower().floor().unique_fmpz()),10**10))
def run(h,d,b,N=11,mt=900,uk=18,enhanced=False,k=8):
    h,d,b=map(a,(h,d,b));start=time.monotonic()
    assert 0<h and 0<d and h*h+d*d<a("0.58")**2 and b<=1 and b>0 and N>=4 and uk>=1 and mt>=1 and mt%10==0
    assert enhanced==2 and 5<=k<=9
    mult,charges=prepare(N,h,d,enhanced,k)
    V=[]
    for j in range(uk):
        maxidx=max(i for i in range(uk) if i*i+j*j<=uk*uk)
        for sign in (-1,1):
            u=sign*ball(d*j/uk,d*(j+1)/uk)
            uc=sign*d*(2*j+1)/(2*uk)
            V.append((u,1+u,(1+u).sqrt(),2*maxidx+1,uc,1+uc,(1+uc).sqrt(),ball(-d/(2*uk),d/(2*uk)),(-a(j*j)/(uk*uk)/5).exp(),(-a(j*j)/(uk*uk)/10).exp()))
    klist=[k]
    M2={k:[] for k in klist};M3={k:[] for k in klist}
    Q2={k:arb_mat(len(V),len(V)) for k in klist}
    Q3={k:arb_mat(len(V),len(V)) for k in klist}
    def flush():
        for k in klist:
            if not M2[k]:continue
            x=arb_mat(M2[k]);y=arb_mat(M3[k])
            Q2[k]+=x.transpose()*x;Q3[k]+=y.transpose()*y
            M2[k].clear();M3[k].clear()

    S4=arb(0);p5=arb(0);p2222=arb(0)
    Qraw={k:[arb(0)]*len(V) for k in klist}

    P={k:[arb(0)]*12 for k in klist}
    tl=a("-2");th=a(10)
    R=h/(1-d/sqrt2) if enhanced else h/(1-d)
    density=(a(Q(comb(2*N+2,N+1),4**(N+1)))/(1-R*R)).sqrt()*R**(N+1)/h**2
    points=[(-2,-1,mt//2),(-1,0,mt//5),(0,4,4*mt),(4,6,mt//2),(6,10,mt//5)]
    for lo,hi,steps in points:
      dx=a(hi-lo)/steps
      for i in range(steps):
        x0=lo+dx*i;x1=lo+dx*(i+1)
        (raw,v2,v3,f),(l,u,norm,F2,F3,F4,diag,M,credit,c3,c4,c5,dp,c6,p4,c5p,c2222)=profile(x0,x1,V,N,h,d,b,mult,charges)
        for k in klist:
            W=P[k];wm=l**k*dx;wp=u**k*dx
            cap=(wm*f).sqrt();dev=(wp*M).sqrt()
            M2[k].append([cap*v for v in v2]);M3[k].append([dev*v for v in v3])
            p5+=wp*c5p;p2222+=wp*c2222
            S4+=min((wm*p4).lower(),(wp*p4).lower())
            W[0]+=wm*F2;W[1]+=wp*F3;W[2]+=wp*F4
            W[3]+=wp*M*density*max(arb(0),(norm**k-1).upper()).sqrt()
            W[4]+=min((wm*diag).lower(),(wp*diag).lower())
            W[10]+=min((wm*dp).lower(),(wp*dp).lower())
            for j,r0 in enumerate(raw):
                Qraw[k][j]+=min((wm*r0).lower(),(wp*r0).lower())
            W[5]+=wm;W[11]+=wp*c6
            W[6]+=wm*credit;W[7]+=wp*c3;W[8]+=wp*c4;W[9]+=wp*c5
        if len(M2[klist[0]])>64:flush()
    flush()
    answer={}

    for k in klist:
        n=k-1
        L=Phi(tl)
        tail=8*(2*L**(a(k)/2+1)/(k*phi(tl))+2*(k*Phi(-th)).sqrt()/th)
        mu=th-P[k][5]+k*phi(th)
        # integrate 1-Phi^k to get mu upper
        # The left endpoints give an upper sum.
        
        factors=P[k]
        V2,V3,V4,VT,VD,_,VC,W3,W4,W5,DP,W6=factors
        pairs=[(i,j) for i,v in enumerate(V) for j in range(min(i,v[3])+1)]
        tilt=a(".0040")
        def pair2(i,j):return Q2[k][i,j]+4*tilt*(V[i][0]+V[j][0])
        v2=min(pair2(i,j).lower() for i,j in pairs)
        v3=min((pair2(i,j)-h/(3*sqrt2)*Q3[k][i,j]).lower() for i,j in pairs)
        V2=v2/4
        V3=max(arb(0),(v2-v3).upper())*sqrt2/4
        assert S4>0
        A=2*n*n/mu*(V2-V4-tail)
        U=2*n*n/mu*W3;W=2*n*n/mu*W4
        B=2*n*n/mu*(V3+p5)
        C=2*n*n/mu*VC
        # projected Taylor estimate by sign 
        good=[]
        for sign in (0,1):
            running=arb(1000);c=arb(0)
            for i in range(uk):
                running=min(running,Qraw[k][2*i+sign].lower())
                c+=running*(2*uk-2*i-1)
            good.append((c/(2*uk*uk)).lower())
        D=2*k/mu*(min(good)+VD.lower()-tail)
        # Objective majorization in the two scalar shape moments.
        assert U>0 and W>0 and B>0
        # VT times 1-(1-zeta)2C, with zeta the value at C=1/2.
        assert N>=8
        zeta=prod(a(1+j)/(1+2*j) for j in range(1,N+1)).sqrt()
        price=2*n*n/mu*tilt
        x4=2*n*n/mu*p2222/4
        tail0=2*n*n/mu*VT
        cost0=x4+tail0+2*n*n/mu*(W5+W6)
        best=None
        for j in range(18,35):
            r=a(j)/50
            lam=price*d/r
            for i in range(20,35):
                z=a(i)/50
                slope=B/(2*z)-C
                if not slope>0:continue
                y=slope+lam-2*x4-2*tail0*(1-zeta)
                if not y>0:continue
                cost=cost0+B*z/2+lam*(r*r-1/a(k))+y/2
                debit=3*y/2-W-lam
                if not debit>0:continue
                cost+=U**2/(4*(y/2+debit/(k-2)))
                cand=((A-cost).lower(),i,j)
                if best is None or cand[0]>best[0]:best=cand
        assert best
        R,*arg=best
        if R>0 and D>0 and mu>0:answer[k]=dict(K=lower(R),D=lower(D))
        if True:
            print(k,'A',round(float(A),6),'B',round(float(B),6),'D',round(float(D),6),'base',round(float(R*h),6),'K',round(float(R),6), 'VT',round(float(2*n*n/mu*VT),5),round(float(2*n*n/mu*W5),5),arg, 'V2,V4,U,W,C',*(round(float(w),6) for w in (V2*2*n*n/mu,V4*2*n*n/mu,U,W,C)),flush=True)
    print('wall',time.monotonic()-start,flush=True)
    return answer


if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions must be enabled")
    dest=Path(sys.argv[1])
    dest.mkdir(parents=True,exist_ok=True)
    with open(sys.argv[2] if len(sys.argv)>2 else 'family.csv') as f:
        for row in csv.DictReader(f):
            params=[row[z] for z in ('h','d','b')]+[int(row[z]) for z in ('N','mt','uk')]
            print(row['row'],params,flush=True)
            data=run(*params,enhanced=int(row.get('enhanced',0)))
            assert 8 in data
            (dest/(row['row']+'.json')).write_text(json.dumps(dict(parameters=params,coeffs=data),indent=2)+'\n')
