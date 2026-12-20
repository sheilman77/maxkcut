import numpy as np,subprocess
from fractions import Fraction as Q
import tails as T
from limits import cubic
if not __debug__:raise RuntimeError("assertions required")

def f(x):
 return T.at(x.numerator)/T.at(x.denominator)
def odd_bound(k,v,e):
 # The intermediate comparison uses this part before adding the trace cost.
 t,u=T.remainder(k,v,e)
 high=t+u*cubic[k-5]/1000000
 if 6<=k<=9:
  assert high<T.at( [2871,2117,1705,1446][k-6] )/10000
 return high
def verify(k,N,c,q,v,e,D):
 n=k-1;m=k-2;I=80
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
 P=[Q(t,10**8)for t in dual[k-5]]
 assert P[2]>=0
 L=[sum(a*b for a,b in zip(row,P))-x for row,x in zip(rows,vals)]
 assert max(L[:-2])<=0
 B,C0,C1=T.exterior(k)
 obj=f(max(L[-2:]))+B*(k*n//2)
 alpha=T.moments(k)[0]
 Dmax=alpha*f(q)*(f(N)-max((f(wa)+C0)*n,(f(wb)+C1)*k/2)*f(q)/2)
 high=odd_bound(k,v,e)
 d=T.at(D)/1000000
 cost=high+T.trace(k,d)
 print(text.strip(),D,*(round(float(t),9)for t in (Dmax,high,cost,obj)),*(round(float(t),8) for t in P),flush=True)
 return d>0 and Dmax>d and cost<f(c) and obj<1
dual=[
 [248959, 1625904, 2890454, 15565646, 21353351],
 [156254, 1613630, 4780710, 14879710, 19477399],
 [66130, 920334, 3873960, 12234852, 16232387],
 [30141, 567222, 3488125, 10685258, 14241758],
 [19870, 423296, 3075133, 9700147, 13026763],
 [12944, 317581, 2818194, 8931642, 12027700],
 [7699, 222261, 2533167, 8231713, 11091986],
 [4282, 149769, 2385272, 7666445, 10438541],
 [3764, 130964, 2084064, 7123716, 9904337],
 [1517, 64735, 1704939, 6613722, 9390006],
 [1386, 58404, 1535497, 6209311, 8931944]]
params=[
 (5,.040,.490,.12,.80,.037,718),
 (6,.052,.302,.142,.84,.033,975),
 (7,.044,.225,.124,.86,.030,616),
 (8,.037,.181,.104,.88,.026,397),
 (9,.032,.155,.091,.88,.024,274),
 (10,.028,.136,.08,.89,.021,196),
 (11,.024,.122,.068,.89,.019,136),
 (12,.021,.111,.061,.89,.017,99),
 (13,.018,.103,.052,.89,.016,69),
 (14,.015,.097,.043,.89,.015,46),
 (15,.013,.092,.038,.89,.013,33)]
if __name__=='__main__':
 assert all([verify(*p) for p in params])
