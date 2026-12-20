from start import *
from pathlib import Path
k=7
root=None
def read7(name):
    mode,name=name.split(":",1) if ":" in name else ("all",name)
    n,mu,*_=scores(k)
    u=int(next(csv.DictReader(open(root/(name+'.csv'))))['u'])
    pf=readprofile(k,root/(name+'.csv'))
    gains={}
    for line in open(root/(name+'.gain')):
        l,h,g,*extra=map(int,line.strip().split(','))
        if mode=='short' and l>=0:continue
        if mode=='base':continue
        m,r=extra if extra else (0,0)
        d=R(m)/(6*k*k)
        alpha=R(r)/1000
        assert -u<=l<h<=u
        for i in range(l+1000,h+1000):
            assert i not in gains
            gains[i]=(R(g)*n*mu**2/1000-d*alpha**2*k,d*alpha*R(k).sqrt(),-d)
    return u,pf,gains

def gainstep(name,ll=501,hh=1274,table='y7',j0=28,flex=10,radius=None,dbg=False):
    n,mu,F,m,*_=scores(k)
    u,pf,gains=read7(name)
    assert max(1000-ll,hh-1000)<=u
    A,B0,C,U,E=pf
    be,ep,e1=make(k,table,ll,hh,j0,flex)
    lookup=be,ep,e1,min(be),max(be)+1
    E+=A*ep
    assert A>0 and B0>0 and E>0
    data=[]
    for i in range(ll,hh):
        ga,gu,gb=gains.get(i,(0,0,0))
        B=B0+gb
        assert B>0
        val,st,ax,bx=max((((a-C+ga)-(b-U-gu)**2/B).lower(),st,a-C+ga,b-U-gu) for st,a,b in candidates(k,i,pf,lookup,j0,flex))
        me=B-bx*bx/ax if ax>0 else R(-1)
        if dbg and i%25==0:print('panel',i,st,*[round(float(x),6) for x in (val,me,val*(1-R(i)/1000)**2,E*k)],flush=True)
        data.append((i,val,ax,bx,B,me))
    D,minrow=min((row[-1].lower(),row[0]) for row in data)
    assert D>0,(name,minrow,D)
    lo=1000;hi=1000;V=R(0);Z=R(0);W=R(0)
    for i,target,ax,bx,B,me in data:
        assert target>0
        d=R(999-i if i<1000 else i-1000)/1000
        g=(ax-bx*bx/(B+D/(k-1)))*d*d
        if g>E*k:continue
        lo=min(lo,i);hi=max(hi,i+1)
        V=V.max(E/target)
        Z=Z.max(E/me)
        ga,gu,gb=gains.get(i,(0,0,0))
        W=W.max(C-ga+(U+gu)**2/B)
    z=Z.sqrt()
    if z<1:hi=min(hi,int((1000*k*phi((1-2*(1+z)/k).erfinv()*sqrt2)/m[1]).upper().ceil().unique_fmpz()))
    assert lo<1000<hi
    out=(lo,hi,V,z,(E+W*V)/A)
    print(name,table,j0,flex,*map(float,out),flush=True)
    return out

def final(name='q750',ll=501,hh=1274,table='y7',j0=28,flex=24,supports=((6,4),),dbg=False):
    n,mu,F,m,*_=scores(k)
    u,pf,gains=read7(name)
    assert max(1000-ll,hh-1000)<=u
    A,B0,C,U,E=pf
    be,ep,e1=make(k,table,ll,hh,j0,flex)
    lookup=be,ep,e1,min(be),max(be)+1
    assert A>0 and B0>0 and E>0
    items=[]
    for l,h in supports:
        lam=R(l)/100;tau=R(h)/100
        assert A>lam
        data=[]
        for i in range(ll,hh):
            ga,gu,gb=gains.get(i,(0,0,0))
            B=B0+gb
            assert B>0
            best=R(-1e6)
            L=R(i-1000)/1000;H=R(i-999)/1000
            for st,a,b in candidates(k,i,pf,lookup,j0,flex):
                ax=(1-lam/A)*a-C+ga-lam
                bx=(1-lam/A)*b-U-gu
                t=ax-bx*bx/B
                s=lam+bx*tau/B
                def p(x):return t*x*x-2*s*x-tau*tau/B
                if t>0:v=p((s/t).max(L).min(H))
                elif t<0:v=p(L).min(p(H))
                else:v=p(L.union(H))
                best=best.max(v)
            assert best>R(-10)
            data.append(best.lower())
        z=min(data)
        margin=[v+(k-1)*z-k*(E+(A-lam)*ep) for v in data]
        if dbg:print(l,h,'min',float(z),'margins',*[round(float(v),6)for v in margin[:215:25]],flush=True)
        items.append(margin)
    allowed=[i+ll for i,m in enumerate(zip(*items)) if not any(v>0 for v in m)]
    l,h=min(allowed),max(allowed)+1
    print('certify',name,ll,hh,table,j0,flex,'→',l,h,flush=True)
    return l,h

def solve():
    lo,hi=start()
    lo,hi=final('short:q750',lo,hi,'y7',28,24,[(6,4)])
    lo,hi,*_=gainstep('short:q750',lo,hi,'y7',28,24)
    lo,hi=final('short:q734',lo,hi,'z7',34,30,[(9,5)])
    lo,hi=final('q734',lo,hi,'z7',40,25,[(-10,-8)])
    lo,hi,v,z,xi=gainstep('q734',lo,hi,'z7',40,25)
    assert lo>=700 and hi<=1142 and v<R('.025153') and z<R('.24740') and xi<R('.045179')
    return lo,hi

if __name__=='__main__':
    import sys,os
    root=Path(sys.argv[1]).absolute()
    os.chdir(Path(__file__).absolute().parent)
    solve()
