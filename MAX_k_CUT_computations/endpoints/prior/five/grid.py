from base import *
cache_dir=Path('scratch')
cache_dir.mkdir(exist_ok=True)
# grid intervals [0,.8],[.8,3.6],[3.6,6],[6,12], [-1,.2],[.2,.415],[.415,.605],[.605,1].
def mesh(rad,level):
 edges=[(0,800,8),(800,3600,56),(3600,6000,20),(6000,12000,6)] if rad else [(-1000,200,12),(200,415,12),(415,605,19),(605,1000,15)]
 for x,y,p in edges:
    n=p*level
    for j in range(n):
        yield Q(x*n+(y-x)*j,1000*n),Q(x*n+(y-x)*(j+1),1000*n)
def moments(R,rad):
 x=a(R)
 if rad:
    e=(-x*x/2).exp()
    I=[(pi/2).sqrt()*(x/arb(2).sqrt()).erf(),-e]
    for i in range(2,D+4): I.append((i-1)*I[i-2]-x**(i-1)*e)
    return [u/2 for u in I[3:]]
 s=arb(0) if abs(R)==1 else (1-x*x).sqrt()
 I=[(pi/2*x if abs(R)==1 else x.asin())+x*s,-2*s**3/3]
 for i in range(2,D+1):I.append(((i-1)*I[i-2]-2*x**(i-1)*s**3)/(i+2))
 return [u/pi for u in I]
def rows(rad,level):
 grid=list(mesh(rad,level))
 prev=moments(grid[0][0],rad);L=[];p=[]
 for l,h in grid:
    cur=moments(h,rad);m=[x-y for x,y in zip(cur,prev)];prev=cur
    lo=a(l);hi=a(h)
    # integral t^j with t=(x-l)/(h-l)
    q=[sum(comb(j,i)*(-lo)**(j-i)*m[i] for i in range(j+1))/(hi-lo)**j for j in range(D+1)]
    for idx in range(D+1):
        mass=comb(D,idx)*sum((-1)**i*comb(D-idx,i)*q[idx+i] for i in range(D-idx+1))
        assert mass>0
        x=[sum(comb(idx,b)*comb(D-idx,k-b)*lo**(k-b)*hi**b for b in range(k+1))/comb(D,k) for k in range(D+1)]
        L.append([y*mass for y in x] if rad else x);p.append(mass)
 assert sum(p)<1+a('1e-26')
 return L,p
def build(level=1):
 # Prices rounded outwards, signs retained on the linear terms.
 root=cache_dir
 begin=time.time()
 R,_=rows(True,level); Z,p=rows(False,level); M,T,E=field()
 c0=a('.492')
 mid=arb_mat(R)*arb_mat(M)
 mat=[dot([mid[i,j] for j in range(D+1)],[c0**k for k in range(D+1)]) for i in range(len(R))]
 print('Building grid',len(R),len(Z),time.time()-begin,flush=True)
 ctx.prec=100
 def save(name,arr): 
    with open(root/name,'wb') as f:array('q',arr).tofile(f)
 save('shape',[level,len(R),len(Z),da,dp,dw])
 save('angular',[up(v,dw) for v in p])
 save('radial',[u for i,r0 in enumerate(R) for x in [r0[0],(r0[2]-4*r0[0])/arb(8).sqrt(),mat[i],r0[1]*c0] for u in (low(x,da),up(x,da))])
 Z=arb_mat(Z).transpose()
 t1=mid*Z
 save('score',[up(t1[i,j],da) for i in range(len(R)) for j in range(Z.ncols())])
 del t1
 t2=arb_mat([[r[1]] for r in R])*arb_mat([[Z[1,j] for j in range(Z.ncols())]])
 def linear(x):
    value=low(x,da)
    assert x*da<=value+1
    return value
 save('linear',[linear(t2[i,j]) for i in range(len(R)) for j in range(Z.ncols())])
 ctx.prec=480
 print('Grid saved after',round(time.time()-begin,2),'s')
if __name__=='__main__':
 import sys
 build(int(sys.argv[1]) if len(sys.argv)>1 else 1)
