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
    lines.extend(' '.join(str(integer(j)) for j in row) for row in rows)
 out=subprocess.run(['../measure'],cwd=root,input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
 (root/'data').write_text(out.stdout)
def widthdata(k):
 ws=Path(f'w{k}.txt').read_text().splitlines()
 x0=a(ws[0].split()[2]);L=arb(n)/k
 M0=Phi(x0)**k
 M1=integ(lambda x:k*phi(x)*Phi(x)**(k-2)*(x*Phi(x)+phi(x)),-14,x0)+arb(0,'1e-24')
 T0=integ(lambda x:Phi(x)**k,-14,x0)+arb(0,'1e-24')
 arr=[]
 for row in ws:
    kk,_,xx,a0,a1,j,_,beta=row.split()
    assert int(kk)==k and xx==ws[0].split()[2]
    d=arb(int(j))/100
    pi0=L*(a(a1)*(d-1)).max(-a(a0))
    J=mu/(2*k)*(a(beta)*(d-1)**2-d*d-1)-(pi0*M0-L*(d*d-1)*M1/2+T0)/k
    arr.append((d/s,pi0,J))
 return arr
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
def calc(k,scales=(.75,.9,1,1.1)):
 setup(k)
 out=iter(map(int,(root/'data').read_text().split()))
 wid=widthdata(k)
 rows=[];params=[]
 for y0,l0,tests in pr['support']:
    y=a(y0);l=a(l0);d=2*aa*v-y
    x=d/(2*q)
    tail=(1+x*x)*Phi(-x)-x*phi(x)
    E=d*m-q*(m2-1)+q*k*tail
    J=arb(next(out))/S
    C=c+aa*k*v*v-T-y*m-l*E-J-a('1e-14')
    trials=[]
    for g,u,w in tests:
        trials.append((a(g),a(u),-a(u)/k-a(w)**2/(4*r)-arb(next(out))/(S*10**15)))
    for ds in scales:
        sig=y*s*a(str(ds))
        assert 0<=sig<2
        slopes=[];values=[]
        for G,Pi,J0 in (wid if sig>0 else [(arb(0),arb(0),arb(0))]):
            ql=2*aa*v-y+sig*G
            cst=C/k-aa*v*v+y*v+sig*J0
            for g,u,r0 in trials:
                values.append(low(cst+r0-(u+sig*Pi)**2/(4*b0),U))
                slopes.append(low(ql+g,U//N))
        assert max(map(abs,slopes))<10**8 and max(map(abs,values))<5*U
        ids=hull(slopes,values)
        s0=np.array(slopes)[ids];v0=np.array(values)[ids]
        # subtract an upper rational approximation to the leading coefficient
        A=up(aa,10**8)
        def val(x):
            # U/(N^2)=250 ; A*250*x*x <= 1.6e18 
            return v0+s0*x+(-A*250*x*x)//10**8
        rows.append(np.minimum(val(xs),val(xs+1)))
        params.append((y0,l0,ds))
 assert next(out,None) is None
 rows.append(xs*(U//N)-up(m/k,U))
 return np.array(rows,dtype=np.int64),params
targets=[87723931,89190208,90348221,91281792,92047832]
mix=[341337,349969,145459,43839,0]
extra=[0,0,0,0,174]
def certify(k,arr,params):
 goal=Q(targets[k-5],10**8)
 # If S <= 1-goal every lower bound on n(S-1/k) is at most B.
 limq=(k-1)*(1-goal-Q(1,k))
 B=(limq*U).__floor__()
 lim=np.array([B]*(len(arr)-1)+[0],dtype=np.int64)
 good=np.ones(len(xs),bool)
 assert abs(arr).max()<8*U
 for it in range(12):
    new=good&(arr+(k-1)*arr[:,good].min(axis=1)[:,None]<=lim[:,None]).all(axis=0)
    if not new.any():
        print(k,targets[k-5],"all panels excluded",flush=True)
        return
    if (new==good).all():break
    good=new
 alpha='0.84' if k==5 else '0.94'
 first=params.index(('0.16',alpha,.9))
 second=params.index(('0.16',alpha,1))
 m=mix[k-5]
 v=m*arr[first,good]+(1000000-m)*arr[second,good]+extra[k-5]*arr[-1,good]
 lb=Q(int(v.min())*k,10**6*U)
 print(k,targets[k-5],'residual panels',xs[good].min(),xs[good].max(),'margin',float(lb-limq),flush=True)
 assert lb>limq
if __name__=='__main__':
 for arg in sys.argv[1:]:
    k=int(arg)
    prepare(k)
    arr,params=calc(k)
    certify(k,arr,params)
