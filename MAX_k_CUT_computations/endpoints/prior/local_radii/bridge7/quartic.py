"""A sum of squares certificate for the k=7 edge projections."""
import numpy as np,itertools
from flint import fmpz_mat
if not __debug__:raise RuntimeError('assertions required')
def check():
 k=7; e=list(itertools.combinations(range(k),2));ne=len(e)
 A=np.zeros((k,ne),np.int64)
 for j,(a,b) in enumerate(e):A[a,j]=A[b,j]=1
 d=ne-k
 assert abs(fmpz_mat(A[:,:k].tolist()).det())==2
 P=np.r_[np.rint(np.linalg.solve(A[:,:k],-A[:,k:])).astype(np.int64),np.eye(d,dtype=np.int64)]
 assert np.max(np.abs(P))<=1 and np.all(A@P==0)
 B=np.zeros((k,k,d),np.int64)
 for row,(i,j)in zip(P,e): B[i,j]=B[j,i]=row
 mats=[];off=[];el=[]
 for i,j in e:
    u=B[i]-B[j];u[i]=u[j]=0
    mats.append(2*(u.T@u))
    q=B[i].T@B[j]
    off.append(q+q.T)
    el.append(2*np.outer(B[i,j],B[i,j]))
 mats=np.array(mats);off=np.array(off);el=np.array(el)
 t=np.array([2*(b.T@b) for b in B])
 m=d*(d+1)//2; C=np.zeros((m,d,d),np.int64)
 for l,(i,j)in enumerate(itertools.combinations_with_replacement(range(d),2)):C[l,i,j]=C[l,j,i]=1
 T=C.reshape(m,-1)
 def M(q):
    s=q.reshape(len(q),-1)@T.T
    return s.T@s
 def K(q):
    R=q.reshape(len(q),-1)
    V=(R.T@R).reshape(d,d,d,d).transpose(0,2,1,3).reshape(d*d,d*d)
    return T@V@T.T
 Q=t.sum(0)[None,:,:]
 N=[Q,mats,t,off,off+el]
 for q in N:assert np.max(np.abs(q))<100
 D=[K(q)-M(q)for q in N]
 coef=[-37109625,127400378,101253556,-8951578,-85439442]
 G=360100000*K(Q)-100000000*M(mats)-sum(a*b for a,b in zip(coef,D))
 assert G.shape==(105,105) and np.all(G==G.T)
 poly=fmpz_mat((-G).tolist()).charpoly()
 assert all(x>0 for x in poly)
 print("Seven-cell quartic bound 3.601 verified")
if __name__=='__main__':check()
