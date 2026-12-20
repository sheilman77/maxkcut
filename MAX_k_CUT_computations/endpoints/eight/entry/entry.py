"""Eight-label centroid entry. Run regenerate.sh, then provide the verified profile directory."""
from slice import *
from decimal import Decimal
from functools import cache
from tables import tables
if not __debug__:raise RuntimeError('Enable assertions')
def dataV(x):return x+phi(x)/Q(-x)

@cache
def odds(k,s):
 n=k-1
 t=R(s)
 u=R(1)/k
 p=(2*u-1).erfinv()*sqrt2
 h=acb.integral(lambda v,a:(-p*p/(1+v.sin())).exp(),-t.asin(),t.asin(),rel_tol=R('1e-24'),abs_tol=R('1e-24')).real/(4*R.pi())
 e=((1-t)/(1+t)).sqrt()
 hp=Q(-e*p)-Q(-p/e)
 K=k*(hp-k*h)
 assert hp+K*(1-2*u)>0 and 0<K<10
 return t,k*h,K
@cache
def stop(k,H):
 H=R(H);a=(R(k)/(k-1)).sqrt()
 return acb.integral(lambda z,_:k*phi(z)*Q(-z)**(k-1)*(H-a*z)**2,-14,H/a,rel_tol=R('1e-22'),abs_tol=R('1e-22')).real+R(0,'1e-27')
def tail(k,h):return k*((1+h*h)*Q(h)-h*phi(h))
def base(k,t='.84',h='2.4',H='1.35',rt='1'):
 n,mu,F,m,p,f,A2,A3,c,lam,r,d,ta,Lt=scores(k)
 th,ho,K=odds(k,t);a=R(rt);h=R(h)
 E=(ho-th*F)/th**3-A3+(R('.5')-1/R(k)-A2)/n+a*lam*(tail(k,h)+stop(k,H))+n*(1-a)**2*A2
 A=n*mu**2-F/th**2-a*lam*m[1]*h
 B=(R(n)**3-K/th**3)/k**2
 C=a*lam*m[1]*h
 return A,B,C,R(0),E
def plusmom(t,b,d,y):
 return (t+d)*Q(y)+(t*y-2*b)*phi(y)
def support(k,H,h,t,a):
 assert 0<t<1 and H<h
 n,mu,F,m,p,f,A2,A3,c,lam,*_=scores(k)
 b=H-(1-t)*a;d=H*H-(1-t)*a*a
 assert b>0
 # lower interval: nonpositive. Middle: t y²−2 b y+d
 disc=b*b-t*d
 assert disc>0
 lo=(b+disc.sqrt())/t
 assert (b-disc.sqrt())/t<H
 pp=plusmom(t,b,d,lo.min(h))-plusmom(t,b,d,h)
 # upper interval
 b1=b-h;d1=d-h*h;t1=t-1
 disc=b1*b1-t1*d1
 if disc>0:
  lo=((b1+disc.sqrt())/t1).max(h)
  hi=((b1-disc.sqrt())/t1).max(h)
  pp+=plusmom(t1,b1,d1,lo)-plusmom(t1,b1,d1,hi)
 else:assert disc<=0
 y0=lam*(t*m[2]+d-k*pp-k*lam*t*t/(2*n))
 y1=lam*(t+d)
 y2=-2*b*lam*m[1]
 return y0,y1,y2
def refdiff(k):
 n,mu,F,m,p,f,A2,A3,c,lam,r,d,ta,Lt=scores(k)
 lower=next(R(x['lower'])for x in csv.DictReader(open('ratios.csv')) if int(x['k'])==k)
 ref=(1-lower-R(1)/k)*n**3+n*n*F-n*A2
 return ref+A3-(R('.5')-R(1)/k-A2)/n
def readprofile(k,path):
 n,mu,F,*_=scores(k)
 row=next(r for r in csv.DictReader(open(path)) if int(r['k'])==k)
 tiny=R('1.1e-12')
 a,b,c,u,d=[R(row[x]) for x in 'ABCUE']
 return (a+R(0,tiny))*n*mu**2,(b-tiny)*n,(c+tiny)*n*mu**2,(u+R(0,tiny))*n*mu,(d+tiny)*F
@cache
def lowercost(k,H,hres=2000):
    h=(R(H)*hres)
    t=int(round(float(h)))
    assert abs(h-t)<R('1e-20')
    f=[R(1)]*(t+1)
    for n in range(2,k+1):
        s=(R(k*(k-1))/(n*(n-1))).sqrt()/hres
        z=R(0)
        for i in range(1,t+1):
            z+=s*n*phi((i-1)*s)*f[i]
            f[i]=z.min(1)
    return sum(f[i]*(2*(t-i)+1) for i in range(1,t+1))/hres**2
def improve(k,h,H,t='.8'):
    a,b,c,u,e=base(k,t,h,H)
    return a,b,c,u,e+refdiff(k)+scores(k)[9]*(lowercost(k,H)-stop(k,H))
def braces(k,H,h):
    return [support(k,R(H),R(h),R(t)/20,R(a)/20+R(".0001")) for t in [9,11,13,15,17] for a in [0,4,8,12,16,20] if R(H)>(1-R(t)/20)*(R(a)/20) and abs(R(H)-R(a)/20)>R('.001')]

def make(k,table,ll,hh,j0,flex):
    n,mu,F,m,*_=scores(k)
    kl,xs,a0s,a1s,_,low,high,tick,small,_=tables[table]
    assert kl==k and tick in (500,1000) and ll<1000<hh
    x0,a0,a1=map(R,(xs,a0s,a1s))
    assert a1>dataV(x0) and a1<2*a0 and j0>0 and flex>=0
    be={}
    for j,line in enumerate(open(table+'.log'),low):
        K,level,xx,cap,a,i,h,bt=line.split()
        assert int(K)==k and (xx,cap,a)==(xs,a0s,a1s)
        assert int(i)==j and int(h)==j+1 and j<high
        price=a1
        if small and j*2<tick:
            price=price.min(a0/(1-R(j).union(R(j+1))/tick))
            assert price>a1/2
        for t in range(j*1000//tick,(j+1)*1000//tick):
            be[t]=(R(bt),price)
    assert len(be)==(high-low)*1000//tick
    e=2*Q(-x0)**k/mu
    ep=e/(k*phi(x0))+R('1e-20')
    if flex:
        assert not small
        ep+=e*n/k*a1*R(flex)/20*min(hh-1000,1000-ll)/1000
    return be,ep,(e*n/k*a1 if small else R(0))

def candidates(k,i,pf,lookup,j0,flex):
    n,mu,F,*_=scores(k)
    A,B,C,U,E=pf
    be,ep,e1,emin,emax=lookup
    for st in (range(j0,81) if i<1000 else range(10,j0+flex+1)):
        j=R(st)/20
        il=1000+(i-1000)*st//20
        ih=1000-((999-i)*st//20)
        if il<emin or ih>emax:continue
        pr=be[il][1];bt=be[il][0]
        for x in range(il+1,ih):
            bt=bt.min(be[x][0])
            pr=pr.union(be[x][1])
        a=A*((bt-e1)*j*j-(j-1)**2)
        b=A*n*pr*j/(k*mu*R(k).sqrt())
        yield st,a,b

def stage(k,ll,hh,table,pf,brace=(),radius=None,j0=20,flex=0,dbg=False,gains=None):
    n,mu,F,m,*_=scores(k)
    A,B,C,U,E=pf
    be,ep,e1=make(k,table,ll,hh,j0,flex)
    lookup=be,ep,e1,min(be),max(be)+1
    E+=A*ep
    assert A>0 and B>0 and E>0
    lo=10000;hi=0;V=R(0);Z=R(0)
    data=[]
    emin,emax=min(be),max(be)+1
    for i in range(ll,hh):
        ell=R(i)/1000;rr=R(i+1)/1000
        target=R(-1000)
        for st,u,v in candidates(k,i,pf,lookup,j0,flex):
            a=u-C+(n*mu**2*gains.get(i,0) if gains else 0)
            b=v-U
            val=(a-b*b/B).lower()
            if val>target:
                target=val;ax=a;bx=b;best=st
        assert target>R(-100)
        me=B-bx*bx/ax if ax>0 else R(-100)
        if brace and i<800 and me<R(2):
            for y0,y1,y2 in brace:
                aa=ax+(y0+y2*rr)/(1-ell)**2
                b=abs(bx)+abs(y1)/(2*R(k).sqrt()*(1-rr))
                if aa>0 and (y0+y2*rr)>0:
                    v=B-b*b/aa
                    me=me.max(v)
        assert me>0,(i,me,target)
        data.append((i,target,ax,bx,best,me))
    neg=min(t.lower() for i,t,*_ in data if i<1000)
    pos=min(t.lower() for i,t,*_ in data if i>=1000)
    D=min(row[-1].lower() for row in data)
    B0=B+D/(k-1)
    factors={}
    if radius is not None:
        assert pos>0 and neg>0 and all(row[3]>0 for row in data)
        for c in map(R,[0,1,2,3,5,8,15,30,100,10000]):
            for s in [False,True]:
                factors[c.str(),s]=k/B+(k-1)*max(((c+row[3]/B)**2/row[1]).upper() for row in data if (row[0]>=1000)==s)
    for i,target,ax,bx,st,me in data:
        target0=target
        target=ax-bx*bx/B0
        ell=R(i)/1000;rr=R(i+1)/1000
        g=(target*((ell-1)**2)).min(target*((rr-1)**2))
        if brace and i<800:
            for y0,y1,y2 in brace:
                v=(y2+bx*y1/(B0*R(k).sqrt()))
                q=y0+y2-y1*y1/(4*k*B0)
                v=(v*(1-rr)).max(v*(1-ell))
                g=g.max((target*((ell-1)**2)).min(target*((rr-1)**2))+q-v)
        if radius is not None:
            d=1-rr if i<1000 else ell-1
            r=d-radius if i<1000 else d
            for c in map(R,[0,1,2,3,5,8,15,30,100,10000]):
                g=g.max(target0*d*d+((c*r+bx*d/B).max(0))**2/factors[c.str(),i<1000])
        if dbg and i%25==0:print('panel',i,st,*[round(float(x),6) for x in (target,g,E*k,g-E*k)])
        if g>E*k:continue
        assert target0>0,(i,target0,g,E*k)
        lo=min(lo,i);hi=max(hi,i+1)
        V=V.max(E/target0)
        Z=Z.max(E/me)
    z=Z.sqrt()
    if z<1:
        hi=min(hi,int((1000*k*phi((1-2*(1+z)/k).erfinv()*sqrt2)/m[1]).upper().ceil().unique_fmpz()))
    assert lo<1000<hi
    return (lo,hi,V,z,(E+(C+U*U/B).max(0)*V)/A)

def sharpen(k,ll,hh,table,pf,j0,goal,gains):
    # Three independent choices of multipliers are allowed.
    A,B,C0,U,E=pf
    n,mu,*_=scores(k)
    be,ep,e1=make(k,table,ll,hh,j0,0)
    lookup=be,ep,e1,min(be),max(be)+1
    E=E+A*ep
    assert B>0 and A>0 and E>0
    for i in range(ll,hh):
        C=C0-n*mu**2*gains.get(i,0)
        for st,u,v in candidates(k,i,pf,lookup,j0,0):
            if goal[0]=='v':
                test=u-C-(v-U)**2/B-E/R(goal[1])
            elif goal[0]=='z':
                t=B-E/R(goal[1])**2
                assert t>0
                test=u-C-(v-U)**2/t
            else:
                assert goal[0] in ('xi','sum')
                q=1-E/(A*R(goal[1]))
                assert 0<q<1
                test=q*u-C-(q*v-U)**2/B
                if goal[0]=='sum':test-=(1-q)*A
            if test>0:break
        else:
            raise AssertionError((i,j0,goal))
    print('verified',goal)

def initial(k):
    n,mu,F,m,*_=scores(k)
    theta,H,K=odds(k,'.125' if k==9 else '.143')
    ratio=next(R(r['lower']) for r in csv.DictReader(open('ratios.csv')) if int(r['k'])==k)
    assert n*theta>=1 and K<1
    z=(k*k*(1-ratio+H-1/R(k))/(1-K)).sqrt()
    assert z<1 and k*phi((1-2*(1+z)/k).erfinv()*sqrt2)<R('1.70')*m[1]

from pathlib import Path
def read(root,name):
    u=int(next(csv.DictReader(open(root/(name+'.csv'))))['u'])
    pf=readprofile(8,root/(name+'.csv'))
    gains={}
    for line in open(root/(name+'.gain')):
        l,h,g=map(int,line.strip().split(','))
        assert -u<=l<h<=u and g>0
        for i in range(l+1000,h+1000):
            assert i not in gains
            gains[i]=R(g)/1000
    return u,pf,gains
def advance(root,lo,hi,radius,name,table,j0,flex):
    u,pf,gains=read(root,name)
    assert max(1000-lo,hi-1000)<=u,(name,lo,hi,u)
    lo,hi,v,z,xi=stage(8,lo,hi,table,pf,j0=j0,flex=flex,radius=radius,gains=gains)
    print(name,lo,hi,*map(float,(v,z,xi)),flush=True)
    return lo,hi,4*(v+xi)
def entry(root):
    k=8
    initial(k)
    lo,hi=0,1700
    for h,H,table,j in [('1.95','1.14','x8',20),('2.2','1.13','y8',28)]:
        lo,hi,*_=stage(k,lo,hi,table,improve(k,h,H),braces(k,H,h),j0=j)
        print('start',lo,hi,flush=True)
    radius=None
    for name,table,j0,flex in [('f841','y8',31,12),('f830','y8',31,12),
                               ('f830','c108',41,24),('g80','c108',43,24),('g80','c108',41,24)]:
        lo,hi,radius=advance(root,lo,hi,radius,name,table,j0,flex)
    return lo,hi,radius

if __name__=='__main__':
    import sys,os
    root=Path(sys.argv[1]).absolute()
    os.chdir(Path(__file__).absolute().parent)
    lo,hi,radius=entry(root)
    assert lo>=813 and hi<=1129
    _,pf,gains=read(root,'g80')
    for j,goal in [(36,('v','.004973')),(36,('z','.07969')),(42,('xi','.006425'))]:
        sharpen(8,lo,hi,'c108',pf,j,goal,gains)
