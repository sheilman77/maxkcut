"""Tighter seven-label centroid intervals. Input: verified kernel profile directory."""
import entry
from entry import *
import sys,os

@cache
def table7(ll,hh,j0,flex):
    a,ep,ea=make(k,'a7',ll,hh,j0,0)
    b,_,eb=make(k,'b7',ll,hh,j0,0)
    c,_,ec=make(k,'c7',ll,hh,j0,0)
    assert ea==eb==ec==0
    n,mu,*_=scores(k)
    be={**a,**{i:b[i] for i in range(490,710)},**{i:c[i] for i in range(710,1790)}}
    assert set(be)==set(range(240,1790))
    extra=2*Q(R('.53'))**k/mu*n/k*(R('1.085')*(j0+flex)-R('.93')*j0)/20*min(hh-1000,1000-ll)/1000
    return be,ep+extra,R(0),min(be),max(be)+1
@cache
def input7(names):
    if len(names)==1 and names[0].endswith('.ucsv'):
        name=entry.root/names[0]
        u=int(next(csv.DictReader(open(name)))['u'])
        return u,readprofile(k,name),[]
    profiles=[]
    for name in names:
        assert (entry.root/(names[0]+'.csv')).read_bytes()==(entry.root/(name+'.csv')).read_bytes()
        cap,pf,gains=read7(name)
        profiles.append(gains)
    return cap,pf,profiles

def alts(i,profiles):
    ident=(R(0),R(0),R(0))
    options=[ident]+[g[i] for g in profiles if i in g]
    for n,t in enumerate(options):
        yield t
        for s in options[:n]:
            yield tuple((x+y)/2 for x,y in zip(t,s))

@cache
def bounds(ll,hh,lam,tau,z=0,v=0,xi=0,w=0,names=('r730','u730','v730'),j0=35,flex=25):
    n,mu,F,m,*_=scores(k)
    cap,pf,profiles=input7(names)
    assert max(1000-ll,hh-1000)<=cap and hh<=1150
    A,B0,C,U,E=pf
    lookup=table7(ll,hh,j0,flex)
    be,ep=lookup[:2]
    lam,tau,z,v,xi,w=(R(x)/1000 for x in (lam,tau,z,v,xi,w))
    assert A>0 and B0>0 and E>0 and min(z,v,xi,w)>=0 and A>lam+xi
    scale=1-(lam+xi)/A
    out=[]
    for i in range(ll,hh):
        L=R(i-1000)/1000;H=R(i-999)/1000
        W=lam+v+w*(1+H/2)**2
        choices=[(C-ga+W,U+gu,B0+gb-z) for ga,gu,gb in alts(i,profiles) if B0+gb>z]
        allrows=[(a*scale,b*scale) for st,a,b in candidates(k,i,pf,lookup,j0,flex)]
        best=R(-100)
        for c,u,b in choices:
            bc=1/b
            fee=tau*tau*bc
            for a,t in allrows:
                d=t-u
                q=a-c-d*d*bc
                s=lam+d*tau*bc
                def p(x):return x*(q*x-2*s)-fee
                if q>0:lo=p((s/q).max(L).min(H))
                elif q<0:lo=p(L).min(p(H))
                else:lo=p(L.union(H))
                best=best.max(lo)
        assert best>R(-10)
        out.append(best.lower())
    return out,E+(A-lam-xi)*ep

def run():
    ll,hh=700,1142
    n,mu,F,m,*_=scores(k)
    vals,E=bounds(ll,hh,202,-3)
    low=min(vals)
    def exclude(debit):
        return min(i+ll for i,x in enumerate(vals) if not x+(k-1)*low>k*(E-F*debit))
    def target(ll,debit,kw):
        vals,e=bounds(ll,hh,**kw)
        a=sum(kw.get(l,0) for l in ('z','v','xi','w'))
        return (e-F*debit-min(vals))*1000/a
    for credit,idx in [(0,730),(18,756)]:
        debit=R(credit)/1000
        here=exclude(debit)
        print('r730 credit',credit,'new lower',here,flush=True)
        assert here>=idx
        v=target(idx,debit,dict(lam=80,tau=0,v=3450))
        z=target(idx,debit,dict(lam=0,tau=0,z=2210)).sqrt()
        xi=target(idx,debit,dict(lam=9,tau=-29,xi=2704))
        total=2*target(idx,debit,dict(lam=0,tau=0,v=1560,xi=1560))
        arg=dict(lam=76,tau=-15,w=4547) if credit==0 else dict(lam=72,tau=-15,w=4650)
        w=target(idx,debit,arg)
        e=2*n*(w/k).sqrt()/(1-xi)
        print('v,z,xi,sum,w,e',*map(float,(v,z,xi,total,w,e)),flush=True)
        goals=('.01155','.12784','.01359','.02298','.4310') if credit==0 else ('.00996','.11774','.01156','.01947','.3950')
        assert all(x<R(goal) for x,goal in zip((v,z,xi,total,e),goals))
    for credit,idx,l,m,goal in [
        (12,747,74,4600,409),(13,748,73,4620,406),(14,750,73,4620,404),
        (15,751,73,4620,402),(16,753,73,4620,401),(17,755,72,4650,398),
        (20,760,72,4650,392),(22,761,72,4650,388)]:
        debit=R(credit)/1000
        here=exclude(debit)
        print('r730 credit',credit,'new lower',here,flush=True)
        w=target(idx,debit,dict(lam=l,tau=-15,w=m))
        e=2*n*(w/k).sqrt()/(1-R('.01359'))
        print('new e',float(e),'ok',e<R(goal)/1000,flush=True)
        assert here>=idx and e<R(goal)/1000

if __name__=='__main__':
    entry.root=Path(sys.argv[1]).absolute()
    os.chdir(Path(__file__).absolute().parent)
    run()
