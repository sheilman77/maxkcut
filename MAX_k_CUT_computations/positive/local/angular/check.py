"""A sum of squares certificate for the five and six-label edge projections."""
import numpy as np,itertools
from flint import fmpz_mat
if not __debug__:raise RuntimeError('assertions required')
def build(k):
 e=list(itertools.combinations(range(k),2));ne=len(e)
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
 return K(Q),M(mats),np.array(D)
coeffs={
5:(2667,[-1266666667,900000000,1500000000,-1500000000,-1500000000]),
6:(3126,[-15465450,-114886,1500000000,-1500000000,1200203809]),
}
def check(k):
 c,weights=coeffs[k]
 P,B,D=build(k)
 assert max(np.max(abs(t))for t in [P,B,D])<3*10**6 and len(weights)==5 and max(map(abs,weights))<=15*10**8
 M=c*10**5*P-10**8*B-sum(v*t for v,t in zip(weights,D))
 assert len(M)==len(P) and np.array_equal(M,M.T)
 W=np.linalg.inv(np.linalg.cholesky(M.astype(float)))
 V=fmpz_mat([[round(x*10**16)for x in row]for row in W])
 G=V*fmpz_mat(M.tolist())*V.transpose()
 for i,row in enumerate(G.tolist()):
    assert row[i]>sum(abs(x)for j,x in enumerate(row)if i!=j)
 print('Quartic',k,c,'/1000',len(P),flush=True)
if __name__=='__main__':
 for k in coeffs:check(k)
