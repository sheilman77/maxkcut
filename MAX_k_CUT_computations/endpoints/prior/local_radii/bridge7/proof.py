"""Generalized five-cell transfer comparison for 6..9 cells."""
from tables import *
from functools import lru_cache
from pathlib import Path
from math import floor,sqrt
import subprocess
from params import *
import scipy.optimize as so
import warnings
warnings.filterwarnings('ignore')
if not __debug__:raise RuntimeError("assertions required")
assert 6<=k<=9
n=k-1;m=k-2;ne=k*n//2
frac=lambda y:Q(str(y))
high=[Q('.2871'),Q('.2117'),Q('.1705'),Q('.1446')][k-6]
epsB=[Q('.001043'),Q('.000775'),Q('.000605'),Q('.000488')][k-6]
Dmin=Q([975,616,397,274][k-6],10**6)
Dmax=frac(target)
data=Path(os.getenv('FIVETABLES','../cert'))
G=np.load(data/f'certg{k}.npy')
z=np.load(data/f'more{k}.npz')
W,R,pm=z['w'],z['r'],z['p']
assert G.shape==(800,400) and W.shape==(800,) and R.shape==pm.shape==(400,)
assert all(x.dtype==np.float64 and np.all(x>=0) for x in (G,W,R,pm))
for x in (W,R,pm):assert sum(map(Q,x))<Q('1.02')
@lru_cache(None)
def dataset(Ny,Ns,L):
 ctx.prec=128
 assert 1<=L<=20
 kappa=1./(pi/(2*Ny)).cos()/(pi/(4*Ns)).cos()
 vec=[]
 for i in range(Ny+1):
    y=pi*i/Ny
    for j in range(Ns+1):
        x=pi*j/(2*Ns)
        vec.append([dyad(kappa*u) if abs(u).upper()>a('1e-30') else 0.
             for u in [y.cos(),y.sin()*x.cos(),y.sin()*x.sin()]])
 angles=[]
 for j in range(0,400,L):
    h=min(j+L,400)
    weight=sum(map(Q,pm[j:h]))
    if not weight:continue
    lo=Q(j,400);hi=Q(h,400)
    zc=sum(Q(i,400)*Q(pm[i]) for i in range(j,h))/weight
    assert Q(float(weight))==weight
    angles.append([float(v) for v in (lo,hi,zc,1/(m*hi),-1,hi-1/(m*hi),weight)])
 return len(angles),b''.join(t.tobytes()for t in [G,W,R,np.array(vec),np.array(angles)]),Q(up(kappa*kappa,50))
def execute(i):
 Ny,Ns,L,mode,b,q,la,be,ta,l,h,z,sh,rate=params[i]
 Na,packet,_=dataset(Ny,Ns,L)
 args=(Ny,Ns,Na,mode,b,1,sh,q,la,be,ta,l,h,z,rate)
 output=subprocess.check_output(['./bridge',str(k)],input=(' '.join(map(str,args))+'\n').encode()+packet).decode()
 assert output.endswith('END\n')
 Path(f'bound{k}_{i}.txt').write_text(output)
 print('integrated',i,flush=True)
vertex_offset=G.nbytes+W.nbytes+R.nbytes
def near(t):return Q(round(t*1e8),10**8)
def verify(i):
 Ny,Ns,L,mode,b,*x=params[i]
 q,la,be,ta,l,h,z,sh,rate=map(frac,x)
 _,packet,k2=dataset(Ny,Ns,L)
 rows=Path(f'bound{k}_{i}.txt').read_text().splitlines()
 assert rows[-1]=='END' and len(rows)==(Ny+1)*(Ns+1)+1
 p=[]
 # Match every 13-digit C++ row to the input grid, including repeated poles.
 vertices=np.frombuffer(packet,dtype=np.float64,count=3*(Ny+1)*(Ns+1),
                        offset=vertex_offset).reshape(-1,3)
 for line,vertex in zip(rows[:-1],vertices):
    y,r,s,Z,X,Y=map(Q,line.split())
    assert all(abs(q0-Q(float(v0)))<Q('1e-12') for q0,v0 in zip((y,r,s),vertex))
    assert max(map(abs,[y,r,s]))<Q('1.03') and 0<=min(Z,X,Y) and max(Z,X,Y)<200
    p.extend([[1,y,y*y,s*s,0,s**4/k2,0,Z+X*s*s],[1,y,y*y,0,s*s,0,s**4/k2,Z+Y*s*s]])
 U=n*(la*la*Q(k-3,k)+be*be*Q(2*k-4,k)+4*la*be/k)
 V=ta*ta*Q(k,m)/(n-Q('.05')*mode)
 A=(Q(".97186") if not mode else 1)-mode*Q(1,n*n)/Q('.88')**2
 g=epsB*mode
 v=[[ne,0,Q(n,m-1)*sh**2,n,0,Q('3.601'),0,ne*(k2-1)], [ne,0,Q(k,2)*(1-sh**2),0,Q(k,2),0,Q(49,24),ne*(k2-1)]]
 rc=np.array(p,float)
 hess=[]
 for j,t in [(3,5),(4,6)]:
   for e in (2,j,-1):
      row=np.zeros(9)
      if e>=0:row[e]=1
      row[t]=1.6;row[7]=-1
      hess.append(row)
 hess.append([0,0,0,0,0,-1,.76,0,0])
 S=np.vstack([np.c_[-rc[:,:-1],np.zeros((len(p),2))],np.c_[np.array(v,float),-np.ones(2)],hess])
 W=-np.r_[rc[:,-1],float(A-2*h+U),float(A-2*l+V),np.zeros(len(hess))]
 sol=so.linprog(np.r_[np.zeros(8),1],A_ub=S,b_ub=W,bounds=[(None,None)]*5+[(0,None)]*2+[(None,None)]*2,options={'threads':1})
 assert sol.success
 a0,a1,a2,av,ad,hv,hd=map(near,sol.x[:7])
 a0+=Q(1,10**6)
 hv+=Q(1,10**7)
 assert hv>=Q('.76')*hd>=0
 C=[a0,a1,a2,av,ad,hv,hd,max(max(0,a2,av)+Q('1.6')*hv,max(0,a2,ad)+Q('1.6')*hd)]
 assert max(map(abs,C))<1
 for row in p:
    assert sum(c*d for c,d in zip(row[:7],C))>row[-1]+Q(1,10**7)
 terms=[(A,q*bb,q*q*(pp+sum(c*d for c,d in zip(vv,C)))+frac(extra)+g,z)for bb,pp,vv in zip([h,l],[U,V],v)]
 print(i,float(q),*[float(t)for t in C],flush=True)
 return terms
def covers(terms,dl,du):
 L=dl/alphaU;H=du/alphaL
 n0sq=max(2*(1-high)*(la*dl-be)-H*H/n for la,be in budget)
 n1sq=Q('.407')-n*alphaL**2+2*du if du<=Dmax else frac(Nmax)**2
 assert n0sq>0
 J=[]
 for i,t in enumerate(terms):
    lo=0;hi=Q(1)
    for aa,b,c,z in t:
       c+=max(aa*d*d/n+2*z*d for d in [L,H])
       gap=b*b-aa*c
       if gap<=0:hi=-1;break
       v=Q(floor(sqrt(float(gap))*10**9)-1,10**9)
       assert 0<v and v*v<gap
       lo=max(lo,(b-v)/aa);hi=min(hi,(b+v)/aa)
    if lo<hi:J.append((lo,hi,i))
 J.sort();N=Q(0)
 for l,h,i in J:
    if l<=N or l*l<=n0sq:N=max(N,h)
 if N*N<=n1sq:
    print('GAP',round(float(dl),6),[round(sqrt(float(q)),6)for q in (n0sq,n1sq)],[(i,round(float(l),6),round(float(h),6))for l,h,i in J])
    return False
 return True
def all_cases():
 global budget,alphaL,alphaU
 alphaL,alphaU,*rest=map(Q,Path(f'support{k}.txt').read_text().split())
 budget=list(zip(rest[::2],rest[1::2]))
 terms=[verify(i)for i in range(len(params))]
 end=Q('.015')
 lo=end
 hi=n*alphaU**2
 assert any(all(2*(1-high)*(la*d-be)-(d/alphaL)**2/n>frac(Nmax)**2 for d in [lo,hi]) for la,be in budget)
 grid=[Dmin]+[Q(i,50000) for i in range(1,int(50000*Dmax)+1)if Dmin<Q(i,50000)<Dmax]+[Dmax]
 grid+=[Q(i,50000) for i in range(1,int(50000*end)+1)if Dmax<Q(i,50000)]
 ans=[covers(terms,x,y)for x,y in zip(grid,grid[1:])]
 print('Coverage',sum(ans),len(ans))
 assert all(ans)
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='verify':all_cases()
 else:
    for i in sys.argv[1:] if len(sys.argv)>1 else range(len(params)):execute(int(i))
