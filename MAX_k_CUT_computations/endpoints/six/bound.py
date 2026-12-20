import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np

from radgrid import *
import subprocess

if not __debug__:raise RuntimeError('assertions required')
def integ(g,l=-14,b=14):
 y=acb.integral(lambda z,_:g(z),l,b,abs_tol=arb("1e-21"),rel_tol=arb("1e-21")).real
 assert y.is_finite() and y.rad()<arb("1e-14")
 return y
phi=lambda z:(-z*z/2).exp()/(2*pi).sqrt()
Phi=lambda z:(1+(z/arb(2).sqrt()).erf())/2
def setup(k):
 global n,pr,s,r,t,q,mu,v,m,m2,aa,b0,c,T,root
 ctx.prec=145
 n=k-1;pr=read(k);s=(arb(k)/n).sqrt();r=arb(1)/n;t=a(pr['t']);q=a(pr['q'])
 wt=lambda z:k*phi(z)*Phi(z)**n
 mu=integ(lambda z:z*wt(z))+arb(0,'1e-24')
 m=s*mu;v=m/k
 m2=s*s*(integ(lambda z:z*z*wt(z))+arb(0,'1e-24')-arb(1)/k)
 z=(arb(2)/k-1).erfinv()*arb(2).sqrt();e=((1-t)/(1+t)).sqrt()
 hp=Phi(e*z)-Phi(z/e)
 H=k/(4*pi)*integ(lambda x:(-z*z/(1+x.sin())).exp(),-t.asin(),t.asin())
 assert hp>H>0 and r<t<1
 K=k*(hp-H)
 aa=1-r*r/t**2;b0=n-r*r/t**3*K;c=-r*r/t**3*H
 assert aa>0 and b0>0 and 0<q<1 and 0<a(pr['cap'])<1
 T=poly(k,pr)[1]
 root=Path('scratch')/str(k)
def integer(x):
 y=Q(x)*P
 assert y.denominator==1
 return y.numerator
def prepare(k):
 setup(k);lines=[]
 for y0,l0,rows in pr['support']:
    y=a(y0); l=a(l0)
    assert 0<=l<1 and 0<y<2*aa*v
    X=(2*aa*v-y)/(2*q)
    params=[low((1-l)*(2*aa*v-y),P),low((1-l)*q,P),low(l*q,P),up(X,P),len(rows)]
    lines.append(' '.join(map(str,params)))
    for j in range(701):
       z=arb(j)/50
       a0=(z-X)*arb(n).sqrt()
       d0=2*((z-X)*Phi(a0)+phi(a0)/arb(n).sqrt())
       c0=((z-X)**2+1/arb(n))*Phi(a0)+(z-X)*phi(a0)/arb(n).sqrt()-d0*z
       lines.append(f"{max(0,low(d0,P))} {low(c0,P)-28}")
    lines.extend(' '.join(str(integer(j)) for j in row) for row in rows)
 out=subprocess.run(['../measure'],cwd=root,input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
 (root/'data').write_text(out.stdout)
U=10**11;N=20000
xs=np.arange(0,2*N//5,dtype=np.int64)
def hull(slopes,vals):
 # Upper envelope by an ordinary monotone-chain search. Safety comes from testing a single line independently.
 ids=sorted(range(len(slopes)),key=lambda i:(slopes[i],vals[i]))
 H=[];T=[]
 for i in ids:
    while H:
        j=H[-1]
        if slopes[i]==slopes[j]:H.pop();T.pop();continue
        x=(vals[j]-vals[i])/(slopes[i]-slopes[j])
        if x>T[-1]:break
        H.pop();T.pop()
    T.append(x if H else -1.e50);H.append(i)
 return np.array(H)[np.searchsorted(T,(xs+.5))-1]
