from grams import *
import json
def evaluate(G,el,b,gamma,rig=False,name="line.json",top=1,R2=None,order=6):
 q=json.load(open(name))
 n=G.n
 f=G.num
 N=G.deg
 dep=f(q['shift'])
 Q=np.array([[[sum(f(q['Q'][j][x][y])*comb(j,i)*(-dep)**(j-i)for j in range(i,N+1)) for y in range(4)]for x in range(4)]for i in range(N+1)])
 Gm=G.matrices(G.radial(2*(n+1)+39 if R2==None else R2,el,b,order=order),gamma)
 vmax=0.
 for ix,m,d in Gm:
     mat=np.sum(Q[:,ix[:,None],ix[None,:]].transpose(1,2,0)*m,axis=-1)
     vm=np.linalg.eigvalsh(np.array(mat,dtype=float))[-1]
     vmax=max(vm,vmax)
     if rig:
        for i in range(len(mat)):
            for j in range(i+1):
                u=f(int(i==j))*f(top)-mat[i,j]-sum((mat[i,k]*mat[j,k] for k in range(j)),R(0))
                if i==j:
                    assert u>0,(n,vm,i,u)
                    mat[i,j]=u.sqrt()
                else:mat[i,j]=u/mat[j,j]
 return vmax
if __name__=='__main__':
 for k in range(10,16):
    G=Gram(k-1)
    print(k,end=' ')
    for b in [.009,.01,.011,.012,.013]:
        lo,hi=.60,.85
        for j in range(10):
           m=(lo+hi)/2
           if m<=(2*k+39-(k-2+6))*b or evaluate(G,m,b,.75)>1:lo=m
           else:hi=m
        print(b,round(hi,4),end='; ',flush=True)
    print()
