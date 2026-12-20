from centered import *
import numpy as np
import bound
import math
from fractions import Fraction as Q
def scores(N=14,h0='.538',mesh=160):
 h=A(h0)
 bound.setup(k)
 out=[];start=time.time()
 pars=[(A(y),A(str(l))) for y,l,tests in bound.pr['support']]
 for i in range(-mesh//2,3*mesh):
   a=A(i)/mesh;b=A(i+1)/mesh
   T=tabulate(a.union(b),N)
   C=costs(N,h,T)
   if not C:continue
   z,w,r,p,c=C
   ef=(r*(T[0]**2/4-z)-w).lower()
   if not ef>0:continue
   out.append((b,Phi(a)**k*ef/mesh))
 S=bound.s;P=bound.q
 print('score',float(sum(x[1] for x in out)),time.time()-start,flush=True)
 c=[]
 for y,l in pars:
    d=2*bound.aa*bound.v-y
    u=sum(w*((d-2*P*S*x)*S).max(A(0)) for x,w in out)
    c.append([bound.low(u,10**10)])
    print(float(y),float(l),float(u),flush=True)
 np.savetxt('cscore.txt',np.array(c),fmt='%d')
def widths(N=13,h0='.37',mesh=100,base=64,top=124,left=-1,right=2):
 h=A(h0);s=A(5)/6
 full,m2low=prep(N,1250)
 D=np.load('rows.npz')
 Vals=D['support'][:,:,3100:5360].transpose(1,0,2).reshape(2,-1).T
 support=[(int(j),int(t)) for j,t in sorted(set(map(tuple,Vals))) if base<=j<=top and left<=t<=right]
 row=lambda b,t:((s*b*b+1-s).sqrt(),A(13)/15*(b-1)+A(t)/50)
 C=[row(A(j)/100,t) for j,t in support]
 start=time.time();out=[];counts=[]
 for i in range(-mesh//2,3*mesh):
    a=A(i)/mesh;b=A(i+1)/mesh
    V0=V(a);V1=V(b)
    ul=[((V0+pi)/sig).lower() for sig,pi in C]
    uh=[((V1+pi)/sig).upper() for sig,pi in C]
    if min(ul)<A('.54') or max(uh)>A('5.9'):continue
    T=full(min(ul),max(uh))
    if not T[0]<0:continue
    charges=costs(N,h,T)
    if not charges:continue
    z,w,r,p,c=charges
    ef=(r*(T[0]**2/4-z)-w).lower()
    if not ef>0:continue
    weights=Phi(a)**k/mesh
    out.append(weights*ef)
    counts.append(([(m2low(x,y)*(weights*r).sqrt()/2) for x,y in zip(ul,uh)],weights*(r*z+w)))
 if not out: print('no gain',flush=True);return
 F=arb_mat([x[0] for x in counts]);d=sum(x[1] for x in counts)
 G=F.transpose()*F
 z=bound.low(sum(out),10**9)
 B=np.array([[bound.low(G[i,j]-d,10**9) for j in range(len(C))] for i in range(len(C))])
 print('width',base,top,left,right,h0,'point',z/1e9,'pair',B.min()/1e9,'pairnorm',B.min()/1e9*float(h*h),'uniform',B[len(C)//2,len(C)//2]/1e9,'t',time.time()-start,flush=True)
 assert A(int(round(float(h)*1000)))/1000==h or h.overlaps(A(int(round(float(h)*1000)))/1000)
 np.savez(f'g{base}.npz',M=B,pairs=support,h=int(round(float(h)*1000)))
if __name__=='__main__':
 if sys.argv[1]=='scores':scores()
 else: widths(h0=sys.argv[1],base=int(sys.argv[2]),top=int(sys.argv[3]),left=int(sys.argv[4]),right=int(sys.argv[5]))
