from polar import *
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')
k=6;n=5
Sc=10**5
def setup():
 global T,zshape,correction,tab,i,x2low,x2high,pen,wpow,gv,ID,keys,eligible,v,hov,eta0,iters
 b.setup(k)
 T=np.load('rows.npz')
 Q0=T['params'];ID=T['support']
 i=np.arange(8000,dtype=np.int64)
 tab=np.vstack([T['tab'],i*(U//N)-up(b.v)])
 v=b.v
 xl=i*5-down(v,Sc);xh=xl+5; xl-=1
 x2high=np.maximum(xl*xl,xh*xh)*10
 x2low=np.maximum(0,np.maximum(xl,-xh))**2*10
 S=np.loadtxt('cscore.txt',dtype=np.int64)
 correction=[];zshape=[];rows=[]
 for j,(ir,y,l,d) in enumerate(Q0):
   ys,ls,_=b.pr['support'][int(ir)]
   assert Q(str(y))==Q(ys) and Q(str(l))==Q(ls)
   correction.append(low(b.a(ls)*int(S[int(ir)])/10**10,U))
   zshape.append(low(b.a(ys)*b.s*b.a(str(d)),Sc))
 correction=np.array(correction,dtype=np.int64)
 zshape=np.array(zshape,dtype=np.int64)
 assert (correction>=0).all() and correction.max()<U//100 and (zshape>=0).all() and zshape.max()<Sc
 # possible grid values b=0,.02,..1.5
 j=ID[:,0];t=ID[:,1]
 eligible=(j>=46)&(j<=146)
 a=np.maximum(46,j)
 wl=(100*Sc)//a-Sc
 wh=wl+1
 wu=np.maximum(np.abs(wl),np.abs(wh))
 assert wu.max()<2*Sc
 # loss (2+w)^2 w^2 /25, directed
 coef=(160*Sc+160*wh+40*((wu**2+Sc-1)//Sc)+999)//1000
 assert coef.min()>=0 and coef.max()<Sc
 loss=(coef*wu**2+9999)//10000
 # Scale Sc^3=10^15 to U=10^11
 pen=np.max(np.where(eligible,loss,0),axis=0)
 wpow=(5*j*j*Sc)//(5*j*j+10000)
 assert j.max()<=150 and j.min()>=0 and abs(t).max()<=4
 keys=20*j+t+5
 gv=[]
 for name in ['g46.npz','g52.npz','g58.npz','g66.npz']:
  assert Path(name).is_file()
  D=np.load(name)
  pairs=D['pairs']
  labels=pairs[:,0]*20+pairs[:,1]+5
  M=D['M']
  H=int(D['h'])
  assert np.all(M>0) and np.max(M)<10**8
  met=np.full(3200,-1,dtype=np.int64);met[labels]=np.arange(len(labels))
  gv.append((H*H,M,met))
 print('loaded',len(gv),'gains',flush=True)
def low(x,s):return -up(-x,s)
def prune(G,R):
 for it in range(20):
   idx=np.flatnonzero(G)
   if not len(idx):return G
   A=tab[:,idx]
   h=(A+5*A.min(axis=1)[:,None]<=R[:,None]).all(axis=0)
   if np.all(h):break
   G=G.copy(); G[idx]=h
 return G
def obj(G,R,o,d=None):
 if d is None:d=np.zeros(8000,dtype=np.int64)
 return bound(k,tab,R,G,o,d)
def sharpen(R,G,X,z):
 # z lower endpoint times 10^6
 idx=np.flatnonzero(G)
 if len(idx)==0:return np.zeros_like(correction),0
 L=500*max(0,obj(G,R,(pen+499)//500))
 # At scale 1e6 use lower bound z - L
 zlow=max(0,z-(L+99999)//100000)
 w=np.zeros_like(correction)
 if zlow>0:
    for row in range(len(correction)):
      if not eligible[row,idx].all():continue
      # group by price point, detect feasible pairs
      tt=keys[row,idx]
      select=np.full(3200,U,dtype=np.int64)
      np.minimum.at(select,tt,x2low[idx])
      unique=np.flatnonzero(select<U)
      v=select[unique]
      p=(v[:,None]+v<=X)
      if not p.any():continue
      a=wpow[row,idx]
      aa=(5*(unique//20)**2*Sc)//(5*(unique//20)**2+10000)
      assert np.all((tt//20)==ID[row,0,idx])
      r=(int((aa[:,None]*aa)[p].min())*zlow)//(Sc*Sc)
      assert r<2*10**6
      for h,A,F in gv:
        sub=F[unique]
        if sub.min()<0:continue
        g=int(A[sub[:,None],sub][p].min())
        # width improvement in units 1e-11
        w[row]=max(w[row],(min(r,h)*g)//10000)
 return w,L
def calc(lo,hi,talk=True):
 # lo,hi in 1/10000
 e=b.q*b.q*n/(2*k)
 B=up(n*(1-b.a('0.89153415')-arb(1)/k)-e*lo/10000,U)
 z=min(538**2,(lo*100*25)//36)
 A0=B-(correction*z)//10**6
 R=np.r_[A0,0]
 G=np.ones(8000,dtype=bool)
 records=[]
 for a0 in range(8):
    G=prune(G,R)
    if not G.any():return -1
    if lo<7500 or not gv:break
    X=obj(G,R,x2high)
    if X<0:return -1
    w,L=sharpen(R,G,X,lo*100)
    R2=np.r_[A0-(w*zshape)//Sc,0]
    records.append((np.flatnonzero(G)[0],np.flatnonzero(G)[-1],X/U,L/U,w.min()/U,w.max()/U))
    if np.all(R2>=R):break
    R=np.minimum(R,R2)
 G=prune(G,R)
 if not G.any():return -1
 if not hi:raise ValueError("tail remains")
 alpha=b.mu/n;s=(arb(n)/k).sqrt()
 Y=obj(G,R,up(v)-i*(U//N))
 if Y<0:return -1
 y=arb(Y)/U
 W=(b.m-y)**2/k
 assert b.m-y>.5
 sc=10**9
 a=up(v+y/k,sc)+(i+1)*(sc//N)
 X=np.maximum(abs(i*(sc//N)-up(v,sc)),abs((i+1)*(sc//N)-down(v,sc)))
 assert a.max()<sc and X.max()<sc
 x2=(X*X+sc-1)//sc;ax2=(a*x2+sc-1)//sc
 c=up(alpha/(2*s*W),sc)
 assert 0<c<sc*10 and int(ax2.max())*c<8*10**18
 o=up(alpha*s*v)-i*down(alpha*s,U//N)+(c*ax2+sc*sc//U-1)//(sc*sc//U)
 bonus=(i+1)*up(alpha*spectral(k,Q(hi,10000)),U//N)
 val=obj(G,R,o,bonus)
 if talk:print(lo,hi,val/U,records[-1:] or 'base',flush=True)
 return val
