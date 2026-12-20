"""Additional directed estimates in the positive interval, k=16 through 999."""
import csv,sys,json
from pathlib import Path
from fractions import Fraction as Q
from flint import arb as R,ctx

if not __debug__:raise RuntimeError("Do not turn off assertions")
ctx.prec=144
if len(sys.argv) != 2:
    raise SystemExit(f"Usage: {Path(sys.argv[0]).name} ROOT  (directory containing big, above and mid)")
root = Path(sys.argv[1]).resolve()
def a(x):
    if isinstance(x,R):return x
    q=Q(x)
    return R(q.numerator)/q.denominator
def read(path):
    rows={}
    with (root/path).open() as src:
        for s in csv.DictReader(src):
            k=int(s['k'])
            assert k not in rows
            rows[k]={name:a(v) for name,v in s.items()}
    return rows
inputs={}
for path in ('mid/extra/entry16.csv','mid/extra/entry17.csv','mid/mid_entry/entry.csv','big/entry/slices.csv','above/entry/slices.csv'):
    rows=read(path)
    assert not rows.keys() & inputs.keys()
    inputs.update(rows)
assert sorted(inputs)==list(range(16,1001))
eps=R(0,'1e-12')
def moments(k):
    s=inputs[k]
    return s['mu']+eps,1+(s['m2']+eps-1)*(k-1)/k

phi=lambda x:(-x*x/2).exp()/(2*R.pi()).sqrt()
Phi=lambda x:(-x/a(2).sqrt()).erfc()/2
def quant(k):return a(2).sqrt()*(1-a(2)/k).erfinv()

def get_width(k):
    if k<51:
        h,d,b,K,G=readrow('mid/mid_width/tables/f8.json',k)
    elif k<92:
        h,d,b,K,G=readrow('big/width/refined/h.30-d.10.json',k)
    elif k<=220:
        h,d,b,K,G=map(a,['.30','.09','1.12','1.23','.163'])
    elif k<=600:
        h,d,b,K,G=map(a,['.27','.06','1.31','1.68','.180'])
    else:
        h,d,b,K,G=map(a,['.25','.04','1.48','2.11','.186'])
    B=G*(a(k-1)/k)**2-K/(k-2)
    assert B>0 and K>0 and 0<d<h
    D=(h*K).min(2*d*(k*B*K).sqrt())
    assert b*b/(a('.025')*d*k*B)+a(2)/(d*k)<400
    return K,D
def readrow(path,k):
    j=json.loads((root/path).read_text())
    c=j['coeffs'][str(k)]
    h,d,b=map(a,j['parameters'][:3])
    if k<51:K=a(c['K'])
    else:K=a(c['A'])+a(c['B'])/a(2).sqrt()+a(c['C'])/2
    return h,d,b,K,a(c['D'])

bmin={}
prices={}
for path in ('mid/extra/all.log','mid/mid_entry/all.log'):
    index={}
    for line in (root/path).read_text().splitlines():
        k,level,x0,a0,a1,l,h,beta=line.split()
        if int(level)!=0:continue
        k=int(k)
        assert index.get(k,0)==int(l)<int(h)
        assert prices.setdefault(k,(x0,a0,a1))==(x0,a0,a1)
        index[k]=int(h)
        mu,_=moments(k)
        e0=2*Phi(a(x0))**k/(mu*k*phi(a(x0)))+a('1e-20')
        e1=(k-1)*a(a1)*Phi(a(x0))**k/(k*mu)
        assert a(beta)-e1>a('.35')
        bmin[k]=a('.35'),e0
    assert all(h==600 for h in index.values())
assert sorted(bmin)==list(range(16,51))
index={}
for line in (root/'big/entry/dwide.log').read_text().splitlines():
    l,h,left,right,_,beta,*_=line.split()
    for k in range(int(l),int(h)+1):
        assert index.get(k,0)==int(left)<int(right)
        index[k]=int(right)
        assert a(beta)>a('.21')
        mu,_=moments(k)
        x0=a('.78' if k<63 else '.93')
        a0=a('1.147' if k<63 else '1.2')
        e0=2/mu*Phi(x0)**k*(1/(k*phi(x0))+2*a0+1)+a('1e-10')
        bmin[k]=a('.21'),e0
assert sorted(index)==list(range(51,92)) and all(v==1600 for v in index.values())

def proof(k,coef):
    n=k-1
    mu,nu=moments(k)
    mu1,nu1=moments(k+1)
    L=a(k).log()
    rho=coef*mu/(n*n)
    F=mu**2/n
    m=mu*(a(k)/n).sqrt()
    m2=1+(nu-1)*k/n
    assert mu>a('.9')*L.sqrt() and mu>a('1.76')
    assert rho<a('.005') and rho/F<a('.02')
    s=(2*(k*phi(a(0))/m).log()).sqrt()
    t=quant(k)-a('.12')
    a0=s*m+k*Phi(-s)-m2
    D0=m2-m**2
    assert s>0 and D0>=0 and s<2*m and t>0
    ub=a0+s*(k*phi(quant(k))-m)
    qb=quant(2*k)
    qmax=1+2*k*qb*phi(qb)-m2
    tau=(qmax+ub).max(0)/(2*k)
    lam=(m2-1)/k
    g=2*t+2*phi(a(0))*(t+1)**2+2*phi(t)
    h=5
    g+=2*h*(lam+tau)+s*tau
    tail=k*(lam+tau)*((1+h*h)*Phi(-a(h))-h*phi(a(h)))
    raw=2*((nu1+t*t)/ (k+1)-t*(mu-(k-1)*mu1/(k+1)))
    correction=2*(phi(t)-t*Phi(-t))*Phi(t)**(k+1)/(k*phi(t))
    E=raw+correction-(1+(m-t)**2)/k-(m2-1)**2/(2*k*(n-1))
    E+=(a0**2).max(D0**2)/k+tail
    g=(g-2*t/k)*m/2
    A=F+g
    C=4*m**4/k+g
    assert A>0 and C>0 and E>0 and F>rho*A
    y=n**2*(E*rho+rho**2)/(F-rho*A)
    z=rho*C/(F-rho*A)
    beta,ep=bmin.get(k,(1/a(25),a(0)))
    assert beta>z,(k,'beta',beta,z)
    V=(y+n*n*ep)/(beta-z)
    if k<51:
        for j in (1,2,3):
            for rad in (20,27,30,34,40,50):
                if (k*V).sqrt()*j/n>=a(rad)/100:continue
                assert (k*V).sqrt()*j/n<a(rad)/100
                beta=inputs[k]['beta'+str(rad)]*j*j-(j-1)**2
                ep=inputs[k]['err'+str(rad)]
                if beta>z:V=V.min((y+n*n*ep)/(beta-z))
    X=y+z*V
    assert 0<X<a('.00099')*n*n,(k,'X',X)
    Y=X*a('1.001')
    K,D=get_width(k)
    T=(Y/K).max((Y/D)**2)+a('1e-5')
    assert 0<T<a('.90'),(k,'T',T,Y)
    K1=K.min(a('.98')*D/T.sqrt())
    gain=a('1.99')*K1/(K1/n+1/(1+(1-T.sqrt()).sqrt())**2)
    M=6*L.sqrt()
    A1=rho/(1-rho*rho).sqrt()
    cost=coef*((A1/rho)**2*M*k*(nu-1)/(n*(n-1))+(A1/rho)**3*rho*k*M*M*(mu/n+A1*M)+a('3.22')+6*rho)
    cost+=8*n*n/(k**7*mu)
    assert cost<gain,(k,'gain',gain,cost,T)
    return V,Y,T,gain/cost
if __name__=='__main__':
    step=a(1)/64
    assert sum((2*i+1)*step*step*(2+a("1.001")*(i*step/2).exp())*(-(i*step/2).exp()).exp() for i in range(640))<a("3.35")
    assert moments(1000)[0]>quant(1000)
    for k in range(16,1000):
        row=proof(k,a('.25'))
        print(k,*(str(q.str(8))for q in row),flush=True)
