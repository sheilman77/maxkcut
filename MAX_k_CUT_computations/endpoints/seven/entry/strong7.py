"""Universal seven-label profile with a conditional reduction of the profile constant."""
from improve7 import *
from goals7 import goals

def stronger(name,cuts,weights,vm,xm,pos=(150,-12)):
    ll,hh=750,1142
    n,mu,F,m,*_=scores(k)
    def calc(lam,tau,**opts):return bounds(ll,hh,lam,tau,names=(name+'.ucsv',),**opts)
    vals,E=calc(*pos)
    low=min(vals)
    def exclude(delta):
        return min(i+ll for i,x in enumerate(vals) if not x+(k-1)*low>k*(E-F*delta))
    def target(kind,choices,idx,delta):
        v=R(100)
        for l,t,scale in choices:
            vs,C=calc(l,t,**{kind:scale})
            v=v.min((C-F*delta-min(vs[idx-ll:]))*1000/scale)
        return v
    for credit in cuts:
        delta=R(credit)/1000
        idx=exclude(delta)
        v=target('v',vm,idx,delta)
        xi=target('xi',xm,idx,delta)
        w=target('w',weights,idx,delta)
        e=2*n*(w/k).sqrt()/(1-xi)
        i,V,X,H,Z=goals[name][credit]
        z=target('z',[(1,-1,2174)],idx,delta).sqrt()
        assert 1000*z<Z
        assert idx>=i and 10000*v<V and 10000*xi<X and V<=X and 1000*e<H
        print(name,credit,idx,*map(float,(v,xi,e)),flush=True)

def runstrong():
    stronger('t71',[0]+list(range(8,29)),
       [(87,-24,3289),(68,-15,3380),(59,-11,3515),(51,-9,3611)],
       [(99,-11,2660),(88,-12,2750),(78,-12,2950),(72,-14,3100)],
       [(1,0,1795),(30,0,2088),(25,-20,2100),(30,-10,2120)])
if __name__=='__main__':
    entry.root=Path(sys.argv[1]).absolute()
    os.chdir(Path(__file__).absolute().parent)
    runstrong()
