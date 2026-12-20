import numpy as np,subprocess
import sys
sys.path.insert(0,".")
from fractions import Fraction as Q
import tails as T
from limits import cubic

def f(x):
 return T.at(x.numerator)/T.at(x.denominator)
def verify(k,N,c,q,v,e,D):
 n=k-1;m=k-2;I=100
 lam,beta,tau,l,h=(.28,.07,.65,.87,.95) if k==5 else (round(1.28/n,6),0,min(1.1,round(.65+.07*(k-5),3)),.92,1)
 text=' '.join(map(str,(k,I,N,c,lam,beta,tau,l,h,q)))+'\n'
 z=np.load(('tmass%d.npz' if k==5 else 'more%d.npz')%k)
 arrays=[z[t]for t in ('w','r','p' if k==5 else 'a')]
 for a in arrays:
  assert a.dtype==np.float64 and min(a)>=0 and sum(map(Q,a))<Q(11,10)
 Z=np.load('certg%d.npy'%k)
 assert Z.dtype==np.float64 and Z.shape==(800,400)
 payload=text.encode()+b''.join(t.tobytes(order='C') for t in arrays+[Z])
 out=subprocess.check_output(['./edge' if k==5 else './fine'],input=payload).decode().splitlines()
 assert len(out)==1+2*I
 N,c,lam,beta,tau,l,h,q=map(Q,text.split()[2:])
 assert Q('.005')<=N<=Q('.1') and Q('.04')<=c<=Q('.5') and 0<=lam<=Q('.35') and 0<=beta<=Q('.10') and 0<=tau<=Q('1.2') and Q('.7')<=min(h,l)<=max(h,l)<=Q('1.1') and Q('.03')<=q<=Q('.22')
 wa,wb=map(Q,out[0].split())
 assert 0<=min(wa,wb)<=max(wa,wb)<=100
 rows=[];vals=[]
 for j,x in enumerate(out[1:]):
  a,b,z=map(Q,x.split())
  assert 0<=min(a,b,z)<=max(a,b,z)<=100
  r=Q(j-I,I);s=Q(j-I+1,I)
  r2=max(0,r,-s)**2
  L=1-r2
  for p,d in [(0,0),(L,0),(0,L)]:
   for y in [r,s]:
    rows.append([-1,-y,-r2,-p,-d,0]);vals.append(-(z+p*a+d*b))
 Eprice=(lam**2*(1-Q(3,k))+beta**2*(2-Q(4,k))+4*lam*beta/k)*n+2*(1-h)
 Dprice=l*l*tau**2*k/(m*n)+2*(1-l)
 rows.extend([[n*k//2,0,Q(n,2*(m-1)),n,0,-1],[n*k//2,0,Q(k,4),0,Q(k,2),-1]])
 vals.extend([-Eprice,-Dprice])
 P=[Q(t,10**6)for t in [3680,24095,42271,160161,219404]]
 assert P[2]>=0
 L=[sum(a*b for a,b in zip(row,P))-x for row,x in zip(rows,vals)]
 assert max(L[:-2])<=0
 B,C0,C1=T.exterior(k)
 obj=f(max(L[-2:]))+B*(k*n//2)
 alpha=T.moments(k)[0]
 Dmax=alpha*f(q)*(f(N)-max((f(wa)+C0)*n,(f(wb)+C1)*k/2)*f(q)/2)
 high=T.at('.345')+T.at('.084')
 d=T.at(D)/1000000
 cost=high+T.trace(k,d)
 print(text.strip(),D,*(round(float(t),9)for t in (Dmax,high,cost,obj)),*(round(float(t),8) for t in P),flush=True)
 return d>0 and Dmax>d and cost<f(c) and obj<T.at("1.05")
if __name__=="__main__":
 assert verify(5,.055,.45,.154,None,None,1300)
