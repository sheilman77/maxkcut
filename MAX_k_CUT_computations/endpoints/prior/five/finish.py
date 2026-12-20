import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import linprog
from base import *
import json
import warnings
warnings.filterwarnings('ignore',message='Unrecognized options detected')
baseconstants()
TM,co,E=field(); K=c+5*A*v*v-co
rows,data=json.load(open('scratch/data.json'))
f=10**10
N=20000
nn=np.arange(-26*N//100,14*N//100,dtype=np.int64)
# B_i = lower bound on the cell cost, signed comparisons count as
# sum_i B[row, x_i] <= upper[row].
B=[];constraints=[]
for a0,c0,l0,j,arr in rows:
    price=arb(a0*l0+c0*(dp-l0))/dp**2
    k0=K-5*v*price-arb(j)/(dp*da)-arb(l0)/dp*data[str(a0)]['F']/10**10-a('1e-9')
    constraints.append((k0,data[str(a0)],a(Q(l0,dp))))
    xy=[]
    for bt,pr,pw,mc in arr:
        assert max(abs(bt),abs(pr),abs(pw))<=3*dp
        u=arb(pr)/dp;w=arb(pw)/dp
        val=arb(bt)/dp*v-u/5-u**2/(4*b)-w**2/(4*r)-arb(mc)/(da*dw)
        slope=arb(bt)/dp-price
        # integer lower bound denominator f*N^2, using f/N^2=25 and f/N=500000
        lo=low(slope,f//N);hi=up(slope,f//N)
        def evalend(x):
            return low(val,f)-1+np.where(x>=0,lo,hi)*x-up(A*f/N**2*10**6)*(x*x)//10**6
        xy.append(np.minimum(evalend(nn),evalend(nn+1)))
    B.append(np.max(xy,axis=0))
# stochastic comparison bound
B=np.vstack(B+[nn*(f//N)])
assert a('1.16296447364055')*(arb(5)/4).sqrt()-5*v<a('.000234')
assert c/A>a('.297')
sq=np.maximum(nn**2,(nn+1)**2)*(f//N**2)
def arrays(l,u,xc,xm,anchor=True,indep=False,maxloss=0):
    lo=a(l);hu=a(u); xcap=a(xc); xmax=a(xm)
    U=arb(5)/4+(3*hu/4).sqrt()
    L=(arb(5)/4-(3*hu/4).sqrt()).max(arb(0))
    sig=xcap*U/v**2
    s=((a('1.5')+2*(hu/2+(U+a('1/4'))*sig).sqrt())/9).sqrt()
    st=max(42,up(s,100))
    rh=max(-100,min(-60,5*low((L*(1-2*(v+xmax)**2/a('.297'))-1),20)))
    AA=[];bb=[]
    for i,(k0,d,tau) in enumerate(constraints):
        if indep and tau>0:continue
        if tau>0:
            assert st<=85
            Pe=arb(d['pair'][str(rh)])/10**10;T=arb(d['triple'][str(st)])/10**10
            e=((Pe-T)/4+arb(d['m'])/(2*10**10)-T*U)*tau
            p=E+(Pe-T)*tau/2
            loss=up((-e).max(arb(0))*U/v**2,10**6)
        else:
            p=E;loss=0
        assert p>0
        AA.append(B[i]+(-loss*sq)//10**6)
        bb.append(up(-k0-p*lo+a(maxloss),f))
    if anchor: AA.append(B[-1]);bb.append(2340000)
    return np.array(AA),np.int64(bb)
def shave(Aa,R,G=None):
    if G is None:G=np.ones_like(nn,bool)
    for _ in range(8):
        if not G.any():break
        H=G&(Aa+4*Aa[:,G].min(axis=1)[:,None]<=R[:,None]).all(axis=0)
        if np.all(G==H): break
        G=H
    return G
def bound(obj,Aa,R,G,show=False):
    # Dual multipliers are guesses only. Check using bounded exact integer arithmetic.
    if not G.any():return -10**30
    A1=Aa[:,G];o=obj[G]
    res=linprog(-o/f,A_ub=A1/f,b_ub=R/f,A_eq=[np.ones(len(o))],b_eq=[5],options={'threads':1})
    if res.success:
        m=-res.ineqlin.marginals
    else:
        res=linprog(np.r_[np.zeros(len(o)),1.],A_ub=np.column_stack([A1/f,-np.ones(len(R))]),b_ub=R/f,A_eq=[np.r_[np.ones(len(o)),0]],b_eq=[5],bounds=[(0,None)]*len(o)+[(None,None)],options={'threads':1})
        assert res.success
        m=-res.ineqlin.marginals
    k=10**6
    u=np.maximum(0,np.round(k*m)).astype(np.int64)
    assert sum(map(int,u))<10**8 and max(abs(A1).max(),abs(R).max(),abs(o).max())<10**10
    if not np.array_equal(m,np.maximum(m,0)):raise ValueError()
    if show:print([(i,x) for i,x in enumerate(u) if x])
    val=int(u@R)
    if not res.x.shape[0]==len(o):
        if val+5*int((-u@A1).max())<0:return -10**30
        return 5*int(o.max())
    return (val+5*int((o*k-u@A1).max())+k-1)//k
def simple():
    A1,R=arrays(0,0,0,0,indep=True)
    g=shave(A1,R)
    u=bound(sq,A1,R,g); h=bound(-B[-1],A1,R,g)
    print(nn[g].min()/N,(nn[g].max()+1)/N,u/f,h/f)
    for lo in [1,1.5,2,2.5,3,3.5]:
        A1,R=arrays(Q(lo),Q(lo),0,0,indep=True)
        g=shave(A1,R)
        if g.any():print(lo,nn[g].min()/N,(nn[g].max()+1)/N,bound(sq,A1,R,g)/f)
        else:print('empty from',lo);break
if __name__=='__main__':simple()
def proof(l,u,loss=0,quiet=False):
 AA,R=arrays(l,u,0,0,indep=True,maxloss=loss)
 G=shave(AA,R)
 X=bound(sq,AA,R,G)
 if X<0:return -1
 hu=a(u);U=arb(5)/4+(3*hu/4).sqrt()
 for it in range(3):
    xm=Q(int(nn[G].max())+1,N)
    AA,R=arrays(l,u,Q(X,f),xm,maxloss=loss)
    G=shave(AA,R,G)
    X=bound(sq,AA,R,G)
    if X<0:return -1
 xm=Q(int(nn[G].max())+1,N)
 elm=v+a(xm)
 if loss:return X
 assert a(u)<a('2.08')
 # D = alpha(mu-||LU||_*). Truncate mu with signed safe estimates.
 lower=arb(5)/4-(3*hu/4).sqrt()
 deficit=2*arb(5).sqrt()-lower.sqrt()-3*((5-lower)/3).sqrt()
 alpha=a('1.16296447364055')/4
 Yhi=bound(-B[-1],AA,R,G)
 yy=a(Q(Yhi,f))
 Wlo=a('.297').max((5*v-yy)**2/5)
 coeff=(alpha*(2*v+a(xm)+yy/5)/(2*(a('.8')).sqrt()*Wlo)).upper()
 val0=alpha*(4*alpha-5*v*(a('.8')).sqrt()+elm*deficit)
 obj=np.where(nn>=0,-low(alpha*a('.8').sqrt(),f//N)*nn,-up(alpha*a('.8').sqrt(),f//N)*nn)+(up(coeff,10**6)*sq+999999)//10**6
 best=bound(obj,AA,R,G)
 result=up(val0,f)+best
 if not quiet:print(float(l),float(u),nn[G].min()/N,float(xm),X/f,Yhi/f,result/f)
 return result
