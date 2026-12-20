import bound as b
from bound import *
def precise(k,N=1000):
 b.setup(k);ctx.prec=220
 assert k==6
 U=10**8;F=10**9
 L=lambda x:phi(x)/Phi(x)
 V=lambda x:x+L(x)
 G=lambda x:Phi(x).log()+L(x)**2/2
 W=lambda x:Phi(x)**k
 x0=a('-.55')
 T0=integ(W,-14,x0)+a('1e-20')
 const=-b.mu/k-T0/k-a('1e-9')
 step=1/arb(N)
 def panel(i):
    x=step*i;t=x+step/2;y=x+step
    w0=W(t);w1=W(y)
    L0=L(x)
    # |W''| <= k W(y) (k L(x)^2+1).
    d=k*w1*(k*L0**2+1)*step**2/24
    # Weighted mean of V between V(t) and V(t)+K step^2 by monotonicity and Taylor.
    K=(2*k*L0*w1/W(x)+3*L0*(V(y)**2+1))/24
    P=min(arb(0),G(t)+L(t)*K*step**2)
    return low(V(x),U),low(V(t),U),up(V(y),U),up(w0+d,F),-(w0-d)*P
 out=list(zip(*(panel(i) for i in range(-55*N//100,10*N))))
 vl,vm,vr,ww=map(lambda x:np.array(x,dtype=np.int64),out[:4])
 const+=sum(out[4])/N
 tbl=[(low(V(z),U),up(V(z),U),min(0,low(G(z),U))) for z in (a(Q(j,2*N)) for j in range(-24*N,58*N+1))]
 l,r,f=np.array(tbl,dtype=np.int64).T
 assert (np.diff(r)>0).all() and abs(f).max()<4*U and np.max(np.abs(vr))<11*U
 res=[]
 for j in range(0,151,2):
  B=a(Q(j,100));sigma=(a(5)/6*B**2+a(1)/6).sqrt()
  for t in range(-4,5):
    if j<46 and t!=0:continue
    pi0=a(Q(13,15))*(B-1)+a(Q(t,50)) if j>=46 else a("-.525")
    if abs(pi0)>a('.53'):continue
    # round threshold intervals to integer ordinates
    lo=low(pi0,U);hi=up(pi0,U);u=up(sigma,U);d=low(sigma,U)
    assert vl.min()+lo>0 and U/3<d<=u<2*U and max(abs(lo),abs(hi))<U
    yl=(vl+lo)*U//u
    ym=(vm+lo)*U//u
    yr=((vr+hi)*U+d-1)//d
    i=np.searchsorted(r,yl,side='right')-1;g=np.searchsorted(l,yr,side='left')
    assert i.min()>=0 and g.max()<len(l) and np.all(g>i)
    assert (r[i]<=ym).all() and (ym<=r[g]).all()
    # lower secant
    val=f[i]+(f[g]-f[i])*(ym-r[i])//(r[g]-r[i])
    assert val.max()<=0 and abs(val).max()<4*U and ww.max()<2*F
    # sum with another truncation at 1e-10
    h=(ww*val)//(F//100)
    assert max(abs(h))<10**11 and len(h)<10**6
    J=const-pi0/k+a(Q(int(h.sum()),100*U*N))
    res.append((j,t,low(J,10**12)))
 print('precise width data',len(res),float(const),flush=True)
 np.savetxt('envelope.txt',res,fmt='%d')
if __name__=='__main__':precise(6)
