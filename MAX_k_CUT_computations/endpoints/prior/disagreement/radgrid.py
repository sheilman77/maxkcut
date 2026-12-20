from flint import arb,arb_mat,ctx,acb
from math import comb,factorial as fac
from fractions import Fraction as Q
from array import array
from pathlib import Path
import json,sys
D=15; S=10**13;P=10**7
ctx.prec=420
pi=arb.pi()
def a(x): x=Q(x);return arb(x.numerator)/x.denominator
def up(x,s=S):
 z=x*s
 assert z.rad()<arb('0.25')
 return int(z.upper().ceil().unique_fmpz())
def low(x,s=S):return -up(-x,s)
def mesh(rad,level):
 edges=[(0,800,5),(800,4200,38),(4200,6500,12),(6500,14000,6)] if rad else [(-1000,100,10),(100,400,12),(400,600,20),(600,1000,12)]
 for x,y,p in edges:
    n=p*level
    for j in range(n):
        yield Q(x*n+(y-x)*j,1000*n),Q(x*n+(y-x)*(j+1),1000*n)
def moments(R,rad,n):
 x=a(R)
 if rad:
    e=(-x*x/2).exp()
    I=[(pi/2).sqrt()*(x/arb(2).sqrt()).erf(),-e]
    for i in range(2,D+n): I.append((i-1)*I[i-2]-x**(i-1)*e)
    s=arb(n)/2
    return [u/(2**(s-1)*s.gamma()) for u in I[n-1:]]
 s=arb(0) if abs(R)==1 else (1-x*x).sqrt()
 if n%2:
    J=x
    for i in range(2,n-2,2):J=(x*s**i+i*J)/(i+1)
 else:
    J=pi/2*x if abs(R)==1 else x.asin()
    for i in range(1,n-2,2):J=(x*s**i+i*J)/(i+1)
 I=[J,-s**(n-1)/(n-1)]
 for i in range(2,D+1):I.append(((i-1)*I[i-2]-x**(i-1)*s**(n-1))/(i+n-2))
 C=(arb(n)/2).gamma()/(pi.sqrt()*(arb(n-1)/2).gamma())
 return [u*C for u in I]
def rows(rad,level,n):
 grid=list(mesh(rad,level))
 prev=moments(grid[0][0],rad,n);L=[];p=[];mid=[]
 for l,h in grid:
    cur=moments(h,rad,n);m=[x-y for x,y in zip(cur,prev)];prev=cur
    lo=a(l);hi=a(h)
    q=[sum(comb(j,i)*(-lo)**(j-i)*m[i] for i in range(j+1))/(hi-lo)**j for j in range(D+1)]
    for idx in range(D+1):
        mass=comb(D,idx)*sum((-1)**i*comb(D-idx,i)*q[idx+i] for i in range(D-idx+1))
        assert mass>0
        x=[sum(comb(idx,b)*comb(D-idx,k-b)*lo**(k-b)*hi**b for b in range(k+1))/comb(D,k) for k in range(D+1)]
        L.append([y*mass for y in x] if rad else x);p.append(mass)
        mid.append(round(P*(l+h)/2))
 assert abs(sum(p)-1)<a('1e-20')
 return L,p,mid
def poly(k,pr):
 n=k-1;r=arb(1)/n; t=a(pr['t']); q=a(pr['q'])
 M=[[arb(0) for j in range(D+1)] for i in range(D+1)]
 T=q*q*k*(n-1)/(2*r*n)
 for ds,cs in pr['harm'].items():
    d=int(ds)
    assert d>3 and d<=15 and len(cs)<=d//2+1
    wd=r**(d-1) if d%2==0 else r*r*(t**(d-3)-r**(d-3))
    for l,c in enumerate(cs):
        h=d-2*l; c=a(c)
        T+=wd*k*c*c
        g=arb(n-1)/2
        mult=2*wd*c*(arb(fac(l))/g.rising(l)/fac(h)).sqrt()
        for i in range(h//2+1):
            u=mult*(-1)**i*fac(h)/(2**i*fac(i)*fac(h-2*i))
            for j in range(l+1):
                y=u*(-1)**j*(g+j).rising(l-j)/fac(l-j)/fac(j)/2**j
                for z in range(j+1):
                    M[h-2*i+2*j][h-2*i+2*z]+=y*(-1)**z*comb(j,z)
 # tail integrated with chi density
 I=[(-arb(98)).exp(),(pi/2).sqrt()*(arb(14)/arb(2).sqrt()).erfc()]
 for j in range(2,D+n+1):I.append(14**j*I[0]+j*I[j-2])
 I[1]=I[2]
 for j in range(3,D+n+1):I[j]=14**j*I[0]+j*I[j-2]
 assert sum(I[i+n-2]*sum(map(abs,M[i])) for i in range(D+1))+1000*I[n]<a('1e-18')
 return M,T
def read(k):return json.loads(Path(f'fields{k}.json').read_text(),parse_float=str)
def build(k,level):
 n=k-1;pr=read(k)
 ctx.prec=420
 root=Path('scratch')/str(k);root.mkdir(parents=True,exist_ok=True)
 R,_,mr=rows(True,level,n); Z,p,mz=rows(False,level,n)
 M,T=poly(k,pr);c0=a(pr['cap'])
 mid=arb_mat(R)*arb_mat(M)
 ctx.prec=96
 def save(name,arr):
    with open(root/name,'wb') as f:array('q',arr).tofile(f)
 save('shape',[len(R),len(Z)])
 save('angular',[up(v,10**15) for v in p])
 save('mz',mz);save('mr',mr)
 save('radial',[low(x) for i,u in enumerate(R) for x in [u[0],(u[2]-n*u[0])/arb(2*n).sqrt(),u[1]*c0,u[2]*(c0*c0-arb(1)/n),sum(mid[i,j]*c0**j for j in range(D+1))]])
 L=len(R);J=len(Z)
 p1=mid*arb_mat(Z).transpose()
 save('high',(low(p1[i,j]) for i in range(L) for j in range(J)))
 for m in [1,2]:
    u=arb(1)/n if m==2 else arb(0)
    p1=arb_mat([[r[m]] for r in R])*arb_mat([[z[m]-u for z in Z]])
    save(str(m),(low(p1[i,j]) for i in range(L) for j in range(J)))
 print('grid ready',k,flush=True)
if __name__=='__main__':
 for arg in sys.argv[1:]:build(int(arg),1)
