"""Run from the directory containing bound.py after the disagreement replay."""
import os,sys
sys.path.insert(0,os.getcwd())
import bound as b
import numpy as np
from scipy.optimize import linprog
from flint import arb,ctx
from fractions import Fraction as Q
import warnings
warnings.filterwarnings('ignore',message='Unrecognized options detected')
if not __debug__:raise RuntimeError('assertions required')
U=10**11;N=20000;den=10**5
def up(x,s=U):return int((x*s).upper().ceil().unique_fmpz())
def down(x,s=U):return -up(-x,s)
lo=[89153415,90325960,91266498,92036606]
def bound(k,tab,lim,G,o,d):
 if not G.any():return -1000*U
 # LP dual with a distinguished cell
 small=G&(np.arange(len(G))%7==0)
 if not small.any():small=G
 best=1000*U
 ids=np.flatnonzero(G)
 for it in range(5):
  p=sum(small)
  aa=tab[:,small]/U
  v=o[small]/U;w=d[small]/U
  r=linprog(-np.r_[v,v+w],A_ub=np.hstack((aa,aa)),b_ub=lim/U,
    A_eq=np.repeat(np.eye(2),p,axis=1),b_eq=[k-1,1],options={'threads':1})
  if not r.success:
     r=linprog(np.r_[-v,-(v+w),65.],A_ub=np.column_stack([aa,aa,-np.ones(len(aa))]),b_ub=lim/U,
      A_eq=np.column_stack([np.repeat(np.eye(2),p,axis=1),[0,0]]),b_eq=[k-1,1],options={'threads':1})
     assert r.success
  u=np.maximum(0,np.round(-den*r.ineqlin.marginals)).astype(np.int64)
  assert min(map(int,u))>=0 and sum(map(int,u))<10**7
  assert abs(tab).max()<6*U and abs(lim).max()<6*U
  assert abs(o[G]).max()<U and abs(d).max()<U
  y=den*o[G]-u@tab[:,G]
  val=(int(u@lim)+(k-1)*int(y.max())+int((y+den*d[G]).max())+den-1)//den
  best=min(best,val)
  j=ids[y.argmax()];l=ids[(y+den*d[G]).argmax()]
  if (small[j] and small[l]) or (val<0 and np.all(o[G]>=0)):break
  if max(abs(o[G]))<10**7 and int(val)<int(.0003*U):break
  small[j]=True;small[l]=True
 return best
def spectral(k,z):
 n=k-1
 T=Q(k*k,n)+z
 g=Q(k*k)/T
 j=(g.numerator+g.denominator-1)//g.denominator
 assert 2<=j<=n
 q=b.a(Q(k,j));x=b.a((j-1)*(T-Q(k*k,j))/j).sqrt()
 lower=(q-x).sqrt()+(j-1)*(q+x/(j-1)).sqrt()
 return arb(k*n).sqrt()-lower
