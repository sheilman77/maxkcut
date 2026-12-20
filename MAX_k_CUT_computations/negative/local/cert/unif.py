from verify import *
from functools import lru_cache
import scipy.optimize as so
import warnings,os
warnings.filterwarnings('ignore')
if not __debug__:raise RuntimeError("Enable assertions")
rat=lambda v:Q(str(v))
def lo(x,N=10**10):return Q(int((x*N).lower().floor().unique_fmpz())-1,N)
def hi(x,N=10**10):return -lo(-x,N)
H0={5:'.429',6:'.2871',7:'.2117',8:'.1705',9:'.1446',10:'.12659',11:'.11339',12:'.10322',13:'.096',14:'.090',15:'.084'}
red={5:'.05',6:'.04094',7:'.02814',8:'.02453'}
@lru_cache(None)
def prior(k):
 p=params[k-5]
 a,g=T.moments(k)
 n=k-1;m=k-2;theta=T.T(1)/(m*k)
 la=g*(n-1)/(2*n*(T.T(k)/n).sqrt())
 assert theta+(1+theta)*la**2/(4*theta)<T.T('.125')
 H=Q(H0[k])
 if k>=6:
  t,u=T.remainder(k,p[4],p[5])
  assert t+u*cubic[k-5]/10**6<f(H)
  ga=Q(6,5) if k==8 else Q(1) if k in (6,7) else Q(0)
  assert Q(red.get(k,'0')) <= (1-1/(n*rat(p[4]))**2)*ga/n**2+1/(n*rat(p[4]))**4
 assert H<=rat(p[2])
 return H,Q(red.get(k,'0')),T.exterior(k),a
@lru_cache(None)
def load(k):
 z=np.load(('tmass%d.npz' if k==5 else 'more%d.npz')%k)
 arrays=[z[t]for t in ('w','r','p' if k==5 else 'a')]
 for a in arrays:
  assert a.dtype==np.float64 and min(a)>=0 and sum(map(Q,a))<Q(11,10)
 Z=np.load('certg%d.npy'%k)
 assert Z.dtype==np.float64 and Z.shape==(800,400) and np.all(Z>0) and np.isfinite(Z).all()
 return b''.join(t.tobytes(order='C')for t in arrays), Z
def high(k,x):
 return prior(k)[0]*x*(1+7*x)/8
def lower(k,x,y):
 n=k-1
 sig=(1-f(x)**2/n**2).sqrt()
 z=(1-T.T(1)/n**2).sqrt()
 S=lo(z/sig)
 u=f(x)*z/sig;v=f(y)*z/(1-f(y)**2/n**2).sqrt()
 M=10**9
 ix=np.arange(-299,501,dtype=np.int64)[:,None]
 im=np.arange(1,401,dtype=np.int64)[None,:]
 i=299+(np.where(ix<0,(lo(u,M)*M).numerator,min(M,(hi(v,M)*M).numerator))*ix+M-1)//M
 j=(np.minimum(M,(hi(v,M)*M).numerator)*im-1)//M
 assert i.min()>=0 and i.max()<800 and j.min()>=0 and j.max()<400
 Z=load(k)[1]
 return np.nextafter(np.nextafter(float(S),0)*Z[i,j],0)
def run(k,x,y,D,N,q,c,la,be,ta,l,h,I=80,verb=False):
 x,y=map(rat,[x,y]);assert 0<=x<y<=1
 n=k-1;m=k-2
 H,G,(B,C0,C1),alpha=prior(k)
 d=T.at(D)/10**6
 if c is None: c=max(.04,float(hi(f(high(k,y))+T.trace(k,d),10**5)))
 text=' '.join(map(str,(k,I,N,c,la,be,ta,l,h,q)))+'\n'
 N,c,lam,beta,tau,l,h,q=map(Q,text.split()[2:])
 assert Q('.005')<=N<=Q('.1') and Q('.04')<=c<=Q('.5') and 0<=lam<=Q('.35') and 0<=beta<=Q('.10') and 0<=tau<=Q('1.2') and Q('.7')<=min(h,l)<=max(h,l)<=Q('1.1') and Q('.03')<=q<=Q('.22')
 assert f(c)>f(high(k,y))+T.trace(k,d)+T.T('1e-6')
 Z=lower(k,x,y)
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
 if x: Eprice+=(lam**2*(1-Q(3,k))+beta**2*(2-Q(4,k))+4*lam*beta/k)*n/x
 else: assert not lam and not beta
 Dprice=l*l*tau**2*k/(m*n*(2-y))+2*(1-l)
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
 loss=obj-1-f(G*x*x)
 print(text.strip(),D,round(float(x),6),round(float(y),6),*(round(float(t),9)for t in (Dmax,loss)),*( [round(float(t),8) for t in P] if verb else []),flush=True)
 return Dmax>d and loss<0
def std(k,x,y=None,D=None,h=1,l=.92,I=80):
 n=k-1
 _,N,_,q,v,e,D1=params[k-5]
 if k==5:
    N,q,D1,h,l,I=.055,.154,1300,.95,.87,100
 if D is None:D=D1
 if y is None:y=1
 if k==5:la,be,ta=.28,.07,.65
 else:la,be,ta=round(1.28/n,6),0,min(1.1,round(.65+.07*(k-5),3))
 return run(k,x,y,D,N,q,None,round(la*x,6),round(be*x,6),ta,l,h,I)
