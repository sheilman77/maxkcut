from arithmetic import *
import scipy.optimize as so
import warnings
warnings.filterwarnings('ignore')
from math import floor,sqrt
vertex_offset=G.nbytes+W.nbytes+R.nbytes
def near(t):return Q(round(t*1e8),10**8)
def verify(i):
 Ny,Ns,Na,m,b,q,*x=params[i]
 packet,k2=dataset(Ny,Ns,Na)
 rows=Path(f'bound{i}.txt').read_text().splitlines()
 assert rows[-1]=='END' and len(rows)==(Ny+1)*(Ns+1)+1
 p=[]
 k=Q('.68')**2
 # Match every 13-digit C++ row to the input grid, including repeated poles.
 vertices=np.frombuffer(packet,dtype=np.float64,count=3*(Ny+1)*(Ns+1),
                        offset=vertex_offset).reshape(-1,3)
 for line,vertex in zip(rows[:-1],vertices):
    y,r,s,Z,X,Y=map(Q,line.split())
    assert all(abs(q0-Q(float(v0)))<Q('1e-12') for q0,v0 in zip((y,r,s),vertex))
    assert max(map(abs,[y,r,s]))<Q('1.03') and 0<=min(Z,X,Y) and max(Z,X,Y)<200
    p.extend([[1,y,y*y,s*s,0,Z+X*s*s],[1,y,y*y,0,s*s,Z+Y*s*s]])
 q=Q(str(q));la,be,ta,l,h,z=map(lambda x:Q(str(x)),x)
 U=4*(la*la*Q(2,5)+be*be*Q(6,5)+la*be*Q(4,5))
 V=ta*ta*Q(5,3)/Q('3.95' if m else 4)
 A=Q('.9193' if m else '.95')
 g=Q('.001545' if m else 0)
 v=[ [10,0,2*k,4,0,10*(k2-1)], [10,0,Q(5,2)*(1-k),0,Q(5,2),10*(k2-1)] ]
 rc=np.array(p,float)
 S=np.vstack([np.c_[-rc[:,:-1],np.zeros((len(p),2))],np.c_[np.array(v,float),-np.ones(2)],np.c_[np.zeros((3,2)),np.eye(3),-np.ones(3),np.zeros(3)]])
 W=-np.r_[rc[:,-1],float(A-2*h+U),float(A-2*l+V),[0,0,0]]
 sol=so.linprog(np.r_[np.zeros(6),1],A_ub=S,b_ub=W,bounds=[(None,None)]*7,options={'threads':1})
 assert sol.success
 a0,a1,a2,av,ad=map(near,sol.x[:5])
 a0+=Q(1,10**6)
 C=[a0,a1,a2,av,ad,max(0,a2,av,ad)]
 assert max(map(abs,C))<1
 for row in p:
    assert sum(c*d for c,d in zip(row[:5],C))>row[-1]+Q(1,10**7)
 e=Q('0.000004')
 terms=[(A,q*bb,q*q*(pp+sum(c*d for c,d in zip(vv,C)))+e+g,z) for bb,pp,vv in zip([h,l],[U,V],v)]
 print(i,float(q),*[float(t)for t in C],flush=True)
 return terms
def covers(terms,dl,du):
 L=dl/Q('.290742');H=du/Q('.29074')
 n0sq=max(Q(1142,950)*(la*dl-be)-H*H/4 for la,be in budget)
 n1sq=Q('.407')-4*Q('.29074')**2+2*du
 assert n0sq>0
 J=[]
 for i,t in enumerate(terms):
    lo=0;hi=Q(1)
    for aa,b,c,z in t:
       c+=max(aa*d*d/4+2*z*d for d in [L,H])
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
budget=[(Q('.50'),Q('.000092')),(Q('.55'),Q('.000341')),(Q('.57'),Q('.000552'))]
def all_cases():
 terms=[verify(i) for i in range(len(params))]
 grid=[Q(i,10000)for i in range(13,166)]+[Q('.01654')]
 ans=[covers(terms,x,y)for x,y in zip(grid,grid[1:])]
 print('Coverage',sum(ans),len(ans))
 assert all(ans)
if __name__=='__main__':all_cases()
