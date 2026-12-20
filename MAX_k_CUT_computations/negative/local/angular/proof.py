"""Generalized five-cell transfer comparison for 5..9 cells."""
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
assert 5<=k<=9
n=k-1;m=k-2;ne=k*n//2
frac=lambda y:Q(str(y))
high=frac([.429,.2871,.2117,.1705,.1446][k-5])
b0=frac([.05,0,.02814,.02453,0][k-5])
b1=frac(.0807) if k==5 else (1/(n*n*Q('.88')**2) if k<=7 else 0)
epsB=frac([.001545,.001043,.000775,0,0][k-5])
Dmin=Q([1300,975,616,397,274][k-5],10**6)
sa='end' if end else 'res'
margin=Q(0) if end else Q(1,10**16)
Dmax=frac(target)
data=Path(os.getenv('FIVETABLES','../cert'))
G=np.load(data/f'certg{k}.npy')
z=np.load(data/f'more{k}.npz')
W,R,pm=z['w'],z['r'],z['p']
assert G.shape==(800,400) and W.shape==(800,) and R.shape==pm.shape==(400,)
assert all(x.dtype==np.float64 and np.all(x>=0) for x in (G,W,R,pm))
for x in (W,R,pm):assert sum(map(Q,x))<Q('1.02')
def slope():
 global G
 ctx.prec=128
 if end:
    G=np.nextafter(np.nextafter(float(1-high),0)*G,0)
    return
 alpha=acb.integral(lambda x,an:k*x*phi(x)*Phi(x)**n,-12,12).real/n + A(0,a('1e-28'))
 g0=rt*alpha;theta=A(1)/(m*k)
 hh=A(high.numerator)/high.denominator
 for i,row in enumerate(G):
    for j,gd in enumerate(row):
       g=A(gd);D=(g0/g).log()
       L=D+theta*D.min(0)-theta*(1+theta)/2
       z=g*(1+L-hh*(L-a('.875')).max(0))
       w=float(z)-1.e-12
       assert 0<w<1 and A(w)<z
       G[i,j]=w
slope()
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
 Path(f'{sa}{k}_{i}.txt').write_text(output)
 print('integrated',i,flush=True)
def near(t):return Q(round(t*1e8),10**8)
def verify(i):
 Ny,Ns,L,mode,b,*x=params[i]
 q,la,be,ta,l,h,z,sh,rate=map(frac,x)
 k2=dataset(Ny,Ns,L)[2]
 rows=Path(f'{sa}{k}_{i}.txt').read_text().splitlines()
 assert rows[-1]=='END' and len(rows)==(Ny+1)*(Ns+1)+1
 p=[]
 for line in rows[:-1]:
    y,r,s,Z,X,Y=map(Q,line.split())
    assert max(map(abs,[y,r,s]))<Q('1.03') and 0<=min(Z,X,Y) and max(Z,X,Y)<200
    p.extend([[1,y,y*y,s*s,0,Z+X*s*s],[1,y,y*y,0,s*s,Z+Y*s*s]])
 U=n*(la*la*Q(k-3,k)+be*be*Q(2*k-4,k)+4*la*be/k)
 assert mode==0 and (end or la==be==0)
 assert 16<=Ny<=60 and 6<=Ns<=40 and 6<=L<=20 and frac(.5)<=sh<=frac(.85)
 assert frac(.02)<=q<=frac(.20) and 0<=la<=frac(.25) and 0<=be<=frac(.02) and 0<=ta<=frac(1.4) and frac(.3)<=min(l,h)<=max(l,h)<=frac(1.8) and abs(z)<=frac(.35)
 if k==5:assert not la and not be and ta<=1 and max(l,h)<=frac(1.6)
 V=ta*ta*Q(k,m)/(n if end else 2*n)
 A=1-b0 if end else 1+b0
 g=0
 v=[[ne,0,Q(n,m-1)*sh**2,n,0,ne*(k2-1)], [ne,0,Q(k,2)*(1-sh**2),0,Q(k,2),ne*(k2-1)]]
 rc=np.array(p,float)
 S=np.vstack([np.c_[-rc[:,:-1],np.zeros((len(p),2))],np.c_[np.array(v,float),-np.ones(2)],np.c_[np.zeros((3,2)),np.eye(3),np.zeros(3)-1,np.zeros(3)]])
 W=-np.r_[rc[:,-1],float(A-2*h+U),float(A-2*l+V),[0,0,0]]
 sol=so.linprog(np.r_[np.zeros(6),1],A_ub=S,b_ub=W,bounds=[(None,None)]*7,options={'threads':1})
 assert sol.success
 a0,a1,a2,av,ad=map(near,sol.x[:5])
 a0+=Q(1,10**6)
 C=[a0,a1,a2,av,ad,max(0,a2,av,ad)]
 assert max(map(abs,C))<1
 for row in p:
    assert sum(c*d for c,d in zip(row[:5],C))>row[-1]+Q(1,10**7)
 terms=[(A,q*bb,q*q*(pp+sum(c*d for c,d in zip(vv,C)))+frac(extra)+g,z)for bb,pp,vv in zip([h,l],[U,V],v)]
 print(i,float(q),*[float(t)for t in C],flush=True)
 return terms
def covers(terms,dl,du):
 L=dl/alphaU;H=du/alphaL
 n0sq=max((2*(la*dl-be)-margin)/(1-b0 if end else 1+max(b0,b1))-H*H/n for la,be in budget)
 n1sq=min(frac(limit)**2,Q('.407')-n*alphaL**2+2*du)
 assert n0sq>0
 J=[]
 for i,t in enumerate(terms):
    lo=0;hi=Q(1)
    tests=[(aa,b,c,z) for aa,b,c,z in t]
    if not end and b1>b0:tests.extend((1+b1,b,c-epsB,z) for aa,b,c,z in t)
    for aa,b,c,z in tests:
       c+=margin+max(aa*d*d/n+2*z*d for d in [L,H])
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
 alphaL,alphaU,*rest=map(Q,Path(f'{sa}support{k}.txt').read_text().split())
 budget=list(zip(rest[::2],rest[1::2]))
 terms=[verify(i)for i in range(len(params))]
 grid=[Dmin]+[Q(i,50000) for i in range(1,int(50000*Dmax)+1)if Dmin<Q(i,50000)<Dmax]+[Dmax]
 ans=[covers(terms,x,y)for x,y in zip(grid,grid[1:])]
 print('Coverage',sum(ans),len(ans))
 assert all(ans)
if __name__=='__main__':
 if len(sys.argv)>2 and sys.argv[2]=='verify':all_cases()
 else:
    for i in sys.argv[2:] if len(sys.argv)>2 else range(len(params)):execute(int(i))
