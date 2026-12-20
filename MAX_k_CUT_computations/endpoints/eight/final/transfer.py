from centered import *
def calculate(N=13,mesh=1000,div=70,j=2,hlist=['.33','.39','.45'],amax='.185',bmax='.14'):
    start=time.monotonic()
    a=A('2.98');b=A('1.105')
    def inv(t,u):
        return a+u-((a-t)**2+2*u*(a-b)+u*u).sqrt()
    full,low2=prep(N,mesh)
    print("table",time.monotonic()-start,flush=True)
    hlist=[A(h) for h in hlist]
    profits={h:[] for h in range(len(hlist))}
    rad=A(1)/40
    lo0,hi0={'2':(-15,12),'2.5':(-19,14),'3':(-23,17)}[j]
    assert A(lo0)*rad<=-A(amax)*A(j) and A(hi0)*rad>=A(bmax)*A(j)-A('1e-25')
    eta=[i*rad for i in range(lo0,hi0+1)]
    panels=[box(a,b) for a,b in zip(eta,eta[1:])]
    for i in range(0,int(2.3*div)):
        t=A(i)/div; y=A(i+1)/div
        wl=Phi(t)**k*(a-y)/div
        wu=Phi(y)**k*(a-t)/div
        if not ((a-y)**2+2*eta[0]*(a-b)+eta[0]**2)>0:break
        al=[inv(t,u) for u in eta]
        bu=[inv(y,u) for u in eta]
        l=[(min(al[i].lower(),al[i+1].lower())+q(y)).lower() for i,p in enumerate(panels)]
        r=[(max(bu[i].upper(),bu[i+1].upper())+q(t)).upper() for i,p in enumerate(panels)]
        if min(l)<=A('.54') or max(r)>A('5.7'):continue
        tab=full(min(l),max(r))
        if not tab[0]<0:continue
        v=[low2(x,y) for x,y in zip(l,r)]
        for ind,h in enumerate(hlist):
            c=costs(N,h,tab)
            if not c:continue
            z,w,ratio,p,C=c
            naive=wl*(tab[0]**2/4-z)*ratio-wu*w
            if naive>0:
                gains=(wu*(z*ratio+w)).upper()
                profits[ind].append(([y*(wl*ratio).sqrt()/2 for y in v],gains,naive.lower()))
    for ind,h in enumerate(hlist):
        a,b,c=zip(*profits[ind])
        cert={'2':['.15','.135','.112'],'2.5':['.138','.122','.098'],'3':['.125','.108','.084']}
        assert sum(c)*A('12.88')>A(cert[j][ind])
        M=arb_mat(list(a))
        P=M.transpose()*M
        low=min(P[i,j].lower() for i,x in enumerate(panels) for j,y in enumerate(panels) if not x**2+y**2>A('1'))
        cap=1/A('12.88')
        print('h',float(h),'num',len(b),'point',float(sum(c)/cap),'score',(low-sum(b))/cap,'time',time.monotonic()-start,flush=True)
if __name__=='__main__':
    calculate(j=sys.argv[1])

