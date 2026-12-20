import bound as b
from bound import *
def improved(k,base,top,left,right):
 return [(a(Q(int(j),100))/b.s,a(Q(13*(int(j)-100),1500)+Q(int(t),50)) if j>=46 else a("-.525"),a(Q(int(J),10**12)),int(j),int(t)) for j,t,J in np.loadtxt("envelope.txt",dtype=np.int64) if base<=j<=top and left<=t<=right]
def calc(k=6,scales=(.25,.4,.5,.55,.65,.7,.75,.8,.85,.9,.95,1,1.1)):
 b.setup(k)
 n,pr,s,r,t,q,mu,v,m,m2,aa,b0,c,T,root=[getattr(b,x) for x in 'n pr s r t q mu v m m2 aa b0 c T root'.split()]
 out=iter(map(int,(root/'data').read_text().split()))
 wide=improved(k,0,150,-4,4)
 rows=[];params=[];support=[]
 for ir,(y0,l0,tests) in enumerate(pr['support']):
    y=a(y0);l=a(l0);d=2*aa*v-y
    x=d/(2*q)
    tail=(s*s+x*x)*Phi(-x/s)-s*x*phi(x/s)
    E=d*m-q*(m2-1)+q*k*tail
    J=arb(next(out))/S
    C=c+aa*k*v*v-T-y*m-l*E-J-a('1e-14')
    trials=[]
    for g,u,w in tests:
        trials.append((a(g),a(u),-a(u)/k-a(w)**2/(4*r)-arb(next(out))/(S*10**15)))
    if ir not in (1,2,3,4,7,10,13):continue
    # choose exact lines using ordinary arithmetic for selection from 18050 alternatives.
    w=np.array([[float(t) for t in p] for p in wide]);g0,u0,d0=np.array(trials,float).T
    trials_ind=np.arange(len(g0))
    for ds in scales:
        sig=y*s*a(str(ds))
        assert 0<=sig<2
        X=xs[::10]/N
        M=np.full(len(X),-1e20);idx=np.zeros(len(X),int);idg=np.zeros(len(X),int)
        c0=float(sig)
        Z=X[None,:]*w[:,0,None]*c0
        for it in range(len(trials)):
          z=Z+(w[:,2]*c0-(u0[it]+c0*w[:,1])**2/(4*float(b0)))[:,None]
          ii=np.argmax(z,axis=0)
          tp=z[ii,np.arange(len(X))]+g0[it]*X+d0[it]
          G=tp>M;M[G]=tp[G];idx[G]=ii[G];idg[G]=it
        pairs=sorted(set(zip(idx,idg)))
        lines=[]
        for iw,it in pairs:
             G,Pi,J0,j,t=wide[iw]
             ql=2*aa*v-y+sig*G
             cst=C/k-aa*v*v+y*v+sig*J0
             g,u,r0=trials[it]
             lines.append((low(ql+g,U//N),low(cst+r0-(u+sig*Pi)**2/(4*b0),U),j,t))
        slopes,values,ib,ip=map(np.array,zip(*lines))
        assert max(map(abs,slopes))<10**8 and max(map(abs,values))<5*U
        ids=hull(slopes,values)
        s0=slopes[ids];v0=values[ids]
        A=up(aa,10**8)
        def val(x):return v0+s0*x+(-A*250*x*x)//10**8
        rows.append(np.minimum(val(xs),val(xs+1)))
        params.append((ir,float(y),float(l),ds))
        support.append([ib[ids],ip[ids]])
    print(ir,len(rows),flush=True)
 assert next(out,None) is None
 np.savez('rows.npz',tab=rows,params=params,support=support)
if __name__=='__main__':calc()
