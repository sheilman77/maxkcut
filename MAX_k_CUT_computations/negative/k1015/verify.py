"""Uniform negative comparisons, k=10..15. argv[1] = path to prior/proofs.
All decisions proving inequalities use Arb enclosures, including the integrals.
"""
import json,sys
from pathlib import Path
from flint import arb as R, acb, arb_mat, ctx
from fractions import Fraction
from types import SimpleNamespace
if not __debug__: raise RuntimeError("Assertions must be enabled")
ctx.prec=150
base=Path(sys.argv[1])
def A(q):
    if isinstance(q,R): return q
    w=Fraction(q)
    return R(w.numerator)/w.denominator
def phi(x):return (-x*x/2).exp()/(2*R.pi()).sqrt()
def Q(x):return (x/R(2).sqrt()).erfc()/2
def up(x,d=10):
    y=A(int((10**d*x).upper().ceil().unique_fmpz())+1)/10**d
    assert y>x
    return y
def setup(k):
    n=k-1;p=R(n)/k;r=R(k)/(k-2)
    def raw(j):
        val=acb.integral(lambda t,_:k*phi(t)*Q(-t)**n*t**j,-14,14,
                       abs_tol=R('1e-24'),rel_tol=R('1e-24')).real
        assert val.rad()<R('1e-19')
        return val+R(0,'1e-27')
    mu,nu,xi3,om=[raw(j) for j in (1,2,3,4)]
    F=mu**2/n;m=mu/p.sqrt();lam2=n*(nu-1)/(n-1)
    assert mu>1 and lam2>0 and k*phi(R(0))<6*m
    a=(k*(n+2)*xi3-3*(n*n+2*n+2)*mu)/(6*n*(n-2)*(n-1))
    b=((2*n*n+4*n-1)*mu-n*k*xi3)/(2*n*(n-2)*(n-1)*k)
    assert a>0 and b<0
    A3=a*(xi3-3*mu)-b*mu
    A2=lam2**2*k*(n-1)/(2*n**3)
    g11=R(24*n*(n-1)*(n*n+1))/k**3
    g12=R(24*n*n*(n-1))/k**2
    g22=R(4*(n+4)*n*(n-1))/k
    g23=R(12*n*(n-1))/k
    g33=R(6*n*(n-1)*(n+3))/k
    G=arb_mat([[g11,g12,g12],[g12,g22,g23],[g12,g23,g33]])
    b4=arb_mat([[om-6*nu+3],[-2*(nu-1)],[-2*(nu-1)]])
    A4=(b4.transpose()*G.inv()*b4)[0,0]
    odd=R('.5')-F-A3;ev=R('.5')-1/R(k)-A2
    assert odd>0 and ev>A4 and A4>0
    root=base/('lower' if k<12 else '')
    rows={};params={}
    for line in (root/'entry/all.log').read_text().splitlines():
        kk,level,x0,a0,a1,l,h,bt=line.split()
        if int(kk)!=k or int(level) not in (0,1,2):continue
        li,hi=int(l),int(h)
        assert params.setdefault(level,(x0,a0,a1))==(x0,a0,a1)
        x0,a0,a1,bt=map(A,(x0,a0,a1,bt))
        assert x0+phi(x0)/Q(-x0)<a1<2*a0 and bt>0
        price=(a0/(1-A(li)/100)).union(a0/(1-A(hi)/100)).min(a1) if li<50 else a1
        assert price>a1/2
        ls=rows.setdefault(int(level),[])
        assert li==(ls[-1][1] if ls else (0 if int(level)==0 else 50 if int(level)==1 else 66))
        assert li<hi and (li>=50 or hi<=50) and (li>=100 or hi<=100)
        ls.append((li,hi,bt,price,x0,a1))
    assert rows[0][-1][1]==600 and rows[2][-1][1]==134 and rows[1][-1][1]==150
    widths=[]
    for key in (['w8','w11','z1'] if k<12 else ['f8','f10']):
        tab=json.load(open(root/f'final/tables/{key}.json'))
        h,d,b0=map(A,tab['parameters'][:3])
        K,G=[A(tab['coeffs'][str(k)][w]) for w in ('K','D')]
        assert h*h+d*d<1 and K>0 and G>0 and b0>0
        widths.append((h,d,b0,K,G,key))
    return SimpleNamespace(**locals())

def profile(s,j,h,kap=None):
    n,k,p,mu,m,L,F=s.n,s.k,s.p,s.mu,s.m,s.lam2,s.F
    h=A(h);T=k*((1+h*h)*Q(h)-h*phi(h))
    if j==2:
        l=L*(1+R(1)/(n*n))
        H=(1/(n*l)).sqrt()
        assert h>H>0
        c=l*h*m/(2*n*mu**2)
        E=(l*(T+2*H**2*Q(-p.sqrt()*H)**k)+(s.ev-s.A4)/n+2*s.odd/n**2)/(2*F)
        return 1-c,p*p*3/2,c,E+A('1e-16')/F,R(0)
    assert j==3
    q0=R(52);kap=A(kap);w=A('.91')
    assert q0>n and 0<w<1 and n*w>3 and kap>0
    def chi(z):
        return R(2)**A(z)*(q0/2).gamma_upper(R(n)/2+A(z))/(R(n)/2).gamma()
    C0=2*A('1.61')*p.sqrt()-mu/n-2*s.b*q0
    eps=-2*s.b*R(2).sqrt()*(chi('1.5')-q0*chi('.5'))
    assert C0>0 and eps>0
    V=4*phi(R(0))*p.sqrt()/(1-w*w).sqrt()
    a5=R(1)/(3*n**2);a6=R(2)/(3*n**3)
    loss=V/kap*(a5*a5*s.odd/w**5+a6*a6*s.ev/w**6)
    E=(R(2)/3*L*T+eps/3+loss)/F
    c=2*L*h*m/(3*n*mu**2)
    return 1-c,p*p*4/3,c,E+A('1e-16')/F,C0/3+kap+a6*V/w**6

def costs(s,level):
    x0,a1=s.rows[level][0][4:]
    a=2*Q(-x0)**s.k/s.mu
    return (a/(s.k*phi(x0))+R('1e-20')+(0 if level==0 else a*(a1+1)),
            a*s.p*a1 if level==0 else R(0))
def entry(s,level,ll,hh,h):
    k,n,mu,F=s.k,s.n,s.mu,s.F
    a,b,c,d,_=profile(s,2,h)
    A0,B,C,E=a*n*mu**2,b*n,c*n*mu**2,d*F
    eps0,eps1=costs(s,level);E1=E+A0*eps0
    rows=s.rows[level]
    assert ll>=rows[0][0] and hh<=rows[-1][1] and A0>0 and B>0 and C>0 and E1>0
    lo=600;hi=0;v=R(0);z2=R(0)
    for l,h,*_ in rows:
        if h<=ll or l>=hh:continue
        best=R(0);zm=R(0)
        for step in (range(10,29) if (h<=100 or level==2) else [10]):
            j=A(step)/10
            i0=1000+step*(l-100);i1=1000+step*(h-100)
            if i0<10*rows[0][0] or i1>10*rows[-1][1]:continue
            trial=[u for u in rows if u[0]*10<i1 and u[1]*10>i0]
            bt=min(g[2].lower() for g in trial)
            price=trial[0][3]
            for u in trial[1:]:price=price.union(u[3])
            theta=s.p*price/(mu*R(k).sqrt())
            aa=A0*((bt-eps1)*j*j-(j-1)**2)-C
            ab=A0*theta*j
            gp=aa-ab**2/B
            if gp>best:best=gp;zm=B-ab**2/aa
        assert best>0 and zm>0,(k,l,h)
        if (A(l)/100-1).max(1-A(h)/100)>(k*E1/best).sqrt():continue
        lo=min(lo,l);hi=max(hi,h)
        v=v.max(E1/best);z2=z2.max(E1/zm)
    assert lo<hi
    return lo,hi,up(v),up(z2.sqrt()),up((E+C*v)/A0)

def diagonal(s):
    yield (R(0),)*3
    eps,_=costs(s,2)
    for ji in (28,20,32,24,16,36):
        j=A(ji)/10;u=j*(s.k*s.v).sqrt()
        radius=next((i for i in (20,27,30,34) if 100*u<i),None)
        if not radius:continue
        rows=s.rows[2]
        beta=min([row[2].lower() for row in rows if row[0]<100+radius and row[1]>100-radius])
        D=beta*j*j-(j-1)**2
        if D>0:yield D,s.p*rows[0][5]*j/R(s.k).sqrt(),eps*s.n*s.n
def large(s):
    n,p,mu,k=s.n,s.p,s.mu,s.k
    Z=s.z*n/mu
    for h,di,b0,K,G,key in s.widths:
        t=h*A('.9999')
        if not (0<t<2 and t*s.emax<di*2 and t<=h and G*p*p>s.r*K/k):continue
        slope=t*K-p*s.U*Z**2/(t*k)
        Y=slope*2-2*b0*p*s.emax*Z
        a,b,c,d,_=s.profiles[0]
        if slope>0 and Y>0 and a*(1-s.lam)*Y>d+c*n*n*s.v:return
    raise AssertionError('large T')

def polar(s,H):
    f=R(s.n-1)/s.n
    return (1+s.lam).sqrt()/(2*s.mu)*(f/(1+(1-(f*H).sqrt()).sqrt())**2+(1-f)/4)
def cell(s,H,L,el,e):
    if s.r*el**2>H:return True
    k,n,p,r,mu,lam=s.k,s.n,s.p,s.r,s.mu,s.lam
    assert 0<e<p and H>=L>0 and 0<=el<=e and H>el**2
    rows=[]
    for h,di,b0,K,G,key in s.widths:
        t=(h/(H-el**2).sqrt()).min(di/e).min(R(1))
        t=A(int(float(t)*1000000-1))/1000000
        if not (0<t<1 and t*e<=di and t*t*(H-el**2)<=h*h):continue
        rows.append((t*K,t*(G*p*p-K*r/k),2*b0*p,(1-t)*s.U*p/(t*k)))
    vl=(1-lam)/(1+(1+e/p).sqrt())**2
    vh=(1+lam)**2/(1+((1-lam)*(1-e/p)).sqrt())**2
    tau=(1-2*vl.sqrt()).max(2*vh.sqrt()-1)
    assert 0<vl<vh and lam<A('.02')
    for a,b,c,d,charge in s.profiles:
        if charge>0 and not H<1:continue
        slope=charge*polar(s,H) if charge>0 else R(0)
        for D,price,err in s.diags:
            for frac in ([0] if D.is_zero() else [10,20,30,40,55,75]):
                x=frac*a/100;an=a-x;cn=c-x*D;u=-x*price*R(k).sqrt()
                db=d+x*err
                debit=(an/4+cn.max(0)*vh*A('1.03'))*A('1.02')*lam
                J=an-charge/(2*n*mu)+R(0,debit.upper())
                if not J>0:continue
                vc=cn.max(0)*vh+cn.min(0)*vl
                for t,beta,ell,eps in rows:
                    if not b-J*eps>0:continue
                    C1=(J*t-slope).lower()
                    C2=(k*(J*beta-vc)-(abs(J*ell-u)+tau*abs(u))**2/(4*(b-J*eps))).lower()
                    l=L.max(r*el**2)
                    if C2>=0:score=(l*C1).min(H*C1)+el**2*C2-db
                    else:
                        def value(q):return C1*q+C2*(e**2).min(q/r)
                        score=value(l).min(value(H)).min(value((r*e**2).max(l).min(H)))-db
                    if score>0:return True
    return False
def cover(s,H,L,el,e,depth=0):
    if cell(s,H,L,el,e):return 1
    assert depth<10,(s.k,H,L,el,e)
    if (H-L)*3/H>(e-el)/e and (H-L)>A('.00001'):
        m=(H+L)/2
        return cover(s,H,m,el,e,depth+1)+cover(s,m,L,el,e.min((m/s.r).sqrt()).upper(),depth+1)
    m=(el+e)/2
    return cover(s,H,L,m,e,depth+1)+cover(s,H,L,el,m,depth+1)
def main(k):
    s=setup(k)
    l,u,*_=entry(s,0,0,600,'2.4')
    l2,u2,s.v,s.z,xi=entry(s,2,l,u,'3.4')
    s.lam=up(s.v.max(xi))
    # Check the printed length intervals and outward-rounded bounds.
    lo1,hi1,lo2,hi2,pv,pz,pxi=(
        (75,134,92,107,555,41483,915),
        (81,128,93,106,344,35230,644),
        (85,124,94,105,236,30893,484),
        (87,121,95,105,173,27788,380),
        (88,119,95,105,137,25516,309),
        (89,118,95,104,111,23672,257),
    )[k-10]
    assert lo1<=l<u<=hi1 and lo2<=l2<u2<=hi2
    assert all(q*10**6<cap for q,cap in zip((s.v,s.z,s.lam),(pv,pz,pxi)))
    s.emax=s.n*(s.v/k).sqrt()*(2+(k*s.v).sqrt())/(1-s.lam)
    B=up(s.z*s.p/s.mu*A('1.25'),5)
    s.U=(R(2).sqrt()*B*s.r*(s.nu-1)/s.mu+B**2/2).exp()
    assert s.z*s.p*s.U<s.mu*B
    s.profiles=[profile(s,2,'3.4')]+[profile(s,3,h,c) for h,c in [('4','.25'),('4.5','.35'),('4.25','.35')]]
    s.diags=list(diagonal(s))
    assert all(a>0 and b>0 and c>0 and d>0 and L>=0 for a,b,c,d,L in s.profiles)
    large(s)
    cap=['.01','.007','.005','.003','.002','.001'][k-10]
    H=A(4);N=0
    for target in ['2','1','.65','.4','.23','.15','.09','.05','.03','.02','.014','.01','.007','.005','.003','.002','.001']:
        L=A(target)
        e=s.emax.min((H/s.r).sqrt()).upper()
        N+=cover(s,H,L,R(0),e)
        H=L
        if target==cap:break
    D=s.F*(1-(1-s.lam).sqrt()+s.F*polar(s,H)*H/s.mu)
    dm=(15857,10391,7254,5148,3886,2962)[k-10]
    assert D*10**8<dm<[196,136,99,69,46,33][k-10]*100
    print(k,l,u,l2,u2,*[round(float(w),10) for w in (s.v,s.z,s.lam)],cap,N,dm,flush=True)
if __name__=='__main__':
    for k in range(10,16):main(k)
