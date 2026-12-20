from finish import *
def runs():
    for i in range(2):
        ts=Q(-36,10000) if i==1 else 0
        AA,R=arrays(Q(5,2),Q(5,2),0,0,indep=True,maxloss=ts)
        assert bound(sq,AA,R,shave(AA,R))<0
        edges=[0,10,20,30,40,50,60,70,80,84,88,92,95,98,100,*range(101,114),115,120,130,140,160,180,200,225,250] if not i else [0,10,20,30,40,50,75,100,150,200,250]
        mz=-1
        for l,h in zip(edges,edges[1:]):
            z=proof(Q(l,100),Q(h,100),ts)
            if z<0:print('excluded',l,h,flush=True)
            mz=max(z,mz)
        print('worst result',i,mz/f,flush=True)
        assert (mz<165400000 if not i else mz<0)
runs()
