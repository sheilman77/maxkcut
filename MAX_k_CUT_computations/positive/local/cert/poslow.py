from verify import *
from functools import lru_cache
import scipy.optimize as so
import sys,warnings,os
warnings.filterwarnings('ignore')
if not __debug__:raise RuntimeError("Enable assertions")
@lru_cache(None)
def load(k):
 z=np.load(('tmass%d.npz' if k==5 else 'more%d.npz')%k)
 arrays=[z[t]for t in ('w','r','p' if k==5 else 'a')]
 for a in arrays:
  assert a.dtype==np.float64 and min(a)>=0 and sum(map(Q,a))<Q(11,10)
 Z=np.load('small%d.npy'%k)
 assert Z.dtype==np.float64 and Z.shape==(800,400)
 return b''.join(t.tobytes(order='C')for t in arrays), Z
def run(k,D,N,q,ta,l,h,I=80,verb=False):
 la=be=0;c=.04
 n=k-1;m=k-2
 B,C0,C1=T.exterior(k);alpha=T.moments(k)[0]
 d=T.at(D)/10**6

 text=' '.join(map(str,(k,I,N,c,la,be,ta,l,h,q)))+'\n'
 N,c,lam,beta,tau,l,h,q=map(Q,text.split()[2:])
 assert Q('.005')<=N<=Q('.1') and Q('.04')<=c<=Q('.5') and 0<=lam<=Q('.35') and 0<=beta<=Q('.10') and 0<=tau<=Q('1.2') and Q('.7')<=min(h,l)<=max(h,l)<=Q('1.1') and Q('.03')<=q<=Q('.22')
 Z=load(k)[1]
 payload=text.encode()+load(k)[0]+Z.tobytes(order='C')
 out=subprocess.check_output(['./edge' if k==5 else './fine'],input=payload).decode().splitlines()
 assert len(out)==1+2*I
 wa,wb=map(Q,out[0].split());assert 0<=min(wa,wb)<=max(wa,wb)<=100
 rows=[];vals=[]
 for j,v in enumerate(out[1:]):
  a,b,z=map(Q,v.split())
  assert 0<=min(a,b,z)<=max(a,b,z)<=100
  r=Q(j-I,I);s=Q(j-I+1,I)
  r2=max(0,r,-s)**2
  L=1-r2
  for p,d1 in [(0,0),(L,0),(0,L)]:
   for w in [r,s]:
    rows.append([-1,-w,-r2,-p,-d1,0]);vals.append(-(z+p*a+d1*b))
 Eprice=2*(1-h)
 assert not lam and not beta
 Dprice=2*(1-l)
 rows.extend([[n*k//2,0,Q(n,2*(m-1)),n,0,-1],[n*k//2,0,Q(k,4),0,Q(k,2),-1]])
 vals.extend([-Eprice,-Dprice])
 sol=so.linprog([0]*5+[1],A_ub=np.array(rows,float),b_ub=np.array(vals,float),bounds=[(None,None),(None,None),(0,None)]+[(None,None)]*3,options={'threads':1})
 assert sol.success
 P=[Q(round(t*10**8),10**8) for t in sol.x[:5]]
 assert P[2]>=0
 L=[sum(a*b for a,b in zip(row,P))-v for row,v in zip(rows,vals)]
 err=max(L[:-2]);P[0]+=max(0,err)
 obj=f(max(L[-2:])+max(0,err)*(k*n//2))+B*(k*n//2)
 worst=((f(wa)+C0)*n).max((f(wb)+C1)*k/2)
 Dmax=alpha*f(q)*(f(N)-worst*f(q)/2)
 loss=obj-1
 print(text.strip(),D,*(round(float(t),9)for t in (Dmax,loss)),*( [round(float(t),8) for t in P] if verb else []),flush=True)
 return Dmax>d and loss<0
def std(k,l=None,h=1,ta=None,I=90):
 _,N,_,q,v,e,D1=params[k-5]
 if k==5:N,q,D1=.055,.154,1300
 if l is None:l=.90
 if ta is None:ta=round(min(1.2,.58+.07*(k-5)),3)
 return run(k,D1,N,q,ta,l,h,I)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):
   assert std(k),k
