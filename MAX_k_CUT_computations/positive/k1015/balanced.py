"""Uniform balanced interval for ten through fifteen labels.
Arguments: endpoint collection prior/proofs path, positive envelope module directory.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'negative/k1015'))
from verify import *
sys.path.insert(0,sys.argv[2])
from envelope import result
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'k56'))
from radial_profile import result as radial
params={
    10: ('0.99752', '1.11607', '1.93445', '11.5808', '-0.26828', '-0.14', '1.29741', '3.90563', '0.00079436', '0.00339073', '1.3'),
    11: ('1.0626', '1.18911', '1.93', '11.8701', '-0.2688', '-0.14', '1.34647', '4.03391', '0.00065308', '0.00274685', '1.342'),
    12: ('1.12252', '1.23114', '1.93506', '12.17241', '-0.26913', '-0.14', '1.38891', '4.17377', '0.0005459', '0.00230918', '1.384'),
    13: ('1.17331', '1.2756', '1.90431', '12.48839', '-0.26914', '-0.14', '1.42131', '4.31386', '0.0004663', '0.00192779', '1.426'),
    14: ('1.2157', '1.301', '1.95627', '12.71057', '-0.26851', '-0.14', '1.45184', '4.43329', '0.00039974', '0.00165484', '1.468'),
    15: ('1.18124', '1.3338', '1.96913', '13.04752', '-0.25695', '-0.14', '1.4848', '4.3125', '0.00035328', '0.00176432', '1.51'),
}
from functools import cache
ctx.prec=150
@cache
def get(k):return setup(k)
def length(s,xi0,ai,bi):
    k=s.k;lo=0;hi=115;assert k*phi((1-2/R(k)).erfinv()*R(2).sqrt())<s.m*A("1.15")
    for it in range(8):
        level=0 if lo<50 or hi>150 else 1 if lo<66 or hi>134 else 2
        rows=s.rows[level];eps0,eps1=costs(s,level)
        if level==1:
            x0,a1=rows[0][4:];o=2*Q(-x0)**k/s.mu;eps0=o/(k*phi(x0))+R("1e-20");eps1=o*s.p*a1
        c=R(0) if it==0 else bi
        d=xi0 if it==0 else ai
        l0=600;h0=0;v=R(0)
        for l,h,*_ in rows:
            if h<=lo or l>=hi:continue
            best=R(0)
            for step in (range(10,41,2) if h<=100 or level==2 else [10]):
                j=A(step)/10
                i0=1000+step*(l-100);i1=1000+step*(h-100)
                if i0<10*rows[0][0] or i1>10*rows[-1][1]:continue
                bt=min(u[2].lower() for u in rows if u[0]*10<i1 and u[1]*10>i0)
                best=best.max((bt-eps1)*j**2-(j-1)**2-c)
            assert best>0,(s.k,lo,hi,l,h,c)
            vi=(d+eps0)/best
            if (A(l)/100-1).max(1-A(h)/100)>(k*vi).sqrt():continue
            l0=min(l0,l);h0=max(h0,h);v=v.max(vi)
        assert l0<h0
        if it>=1 and l0==lo and h0==hi:break
        lo=l0;hi=h0
    return up(ai+bi*v),v
def shape(s,xi):
    k,n,p,F,mu,eta=s.k,s.n,s.p,s.F,s.mu,A(s.n-1)/s.n
    assert xi<1
    ratio=2*n*n/(1+(1-xi).sqrt())
    Y=ratio*xi
    values=[]
    for h,d,b,K,G,name in s.widths:
        m=k*G*p**2-K*s.r
        if not m>0:continue
        c=(h*K).min(2*d*(K*m).sqrt())
        values.append((ratio*(1/K).max(Y/c**2),name))
    rx,name=min(values,key=lambda q:float(q[0]))
    T=rx*xi
    return T
def local(s,r,enhanced,eps='.02'):
    mu,n,k,p,F=s.mu,s.n,s.k,s.p,s.F
    q0=R(50);u=A('.9');eps=A(eps);L=A("1.22" if enhanced else "1.397");w=A(".70" if enhanced else "1");theta=L*p.sqrt()*(n*p)/s.lam2
    def chi(z):return R(2)**A(z)*(q0/2).gamma_upper(R(n)/2+A(z))/(R(n)/2).gamma()
    a=mu/n;V=4*phi(R(0))*p.sqrt()/(1-u*u).sqrt()
    c=s.lam2/(n*p)
    e3=-2*s.b*R(2).sqrt()*(chi('1.5')-q0*chi('.5'))
    assert -2*s.b*q0-a>0 and e3>0
    C=2*(L+r*(A('1.61')-L))*p.sqrt()-2*w*a+r*(-2*s.b*q0-a)+r*r*V/u**4+eps
    E=c*k*p*Q(theta/p.sqrt())+r*e3+V*r**4*(1-1/R(k)-F-s.A2-s.A3)/(eps*u**4)
    return C,E

from perimeter import perimeter_rules
def tune(k):
    s=get(k);s.widths=[]
    for root,files in [(base/'lower/final/tables',['w8','w9','w10','w11','w12']),(base/'final/tables',['f10','peak'])]:
        for key in files:
            table=json.load(open(root/(key+'.json')))
            if str(k) not in table['coeffs']:continue
            h,d,b=map(A,table['parameters'][:3]);K,G=(A(table['coeffs'][str(k)][v]) for v in ['K','D'])
            assert h>0 and d>0 and K>0 and G>0 and h*h+d*d<1
            s.widths.append((h,d,b,K,G,key))
    return s
def strength(s,L,H,el,e):
    k,n,p=s.k,s.n,s.p
    lower=R(0)
    if s.r*el**2>H:return R(1000)
    for h,d,b,K,G,name in s.widths:
        t=(h/(H-el**2).sqrt()).min(d/e).min(R(1))
        m=k*G*p**2-K*s.r
        if m>0:lower=lower.max(t*(K+m*el**2/H))
    if L>e*e:
      for t,beta,*_ in perimeter_rules(s,H,e,el,L):
        if beta>0:lower=lower.max(t+k*beta*el**2/H)
    return lower
def attempt(k,rs,cap=16,dbg=True,enhanced=False):
    s=tune(k)
    s.rows0=s.rows
    F=s.F;mu=s.mu;n=s.n;p=s.p;eta=R(n-1)/n
    r=R(rs)
    a,b,z=radial(k,rs,params[k]) if enhanced else result(k,rs,odd=True)
    w=A(".70" if enhanced else "1")
    xi,v=length(s,z/F,a/F,b/F)
    Tmax=shape(s,xi)
    C,E=local(s,r,enhanced)
    assert C>0 and E>0 and 0<r<R(".5") and R(1)-1/R(k)-F-s.A2-s.A3>0
    emax=n*(v/k).sqrt()*(2+(k*v).sqrt())/(1-xi)
    s.U=R(1);s.z=R(0);s.rows=s.widths
    nodes=0;qmax=R(0)
    def go(L,H,el,e0,depth):
        nonlocal nodes,qmax
        nodes+=1
        if s.r*el**2>H:return True
        e=e0.min((H/s.r).sqrt())
        assert e<p and H>el**2 and el<=e
        vhi=1/(1+((1-xi)*(1-e/p)).sqrt())**2*(k*e**2/n**2+xi**2)
        t=xi.min((a+b*vhi)/F)
        y=2*n*n*t/(1+(1-t).sqrt())
        W=strength(s,L,H,el,e)
        if W*L>y:return True
        if H*eta<1 and W>0:
            cost=eta/(1+(1-(eta*H).sqrt()).sqrt())**2+(1-eta)/4
            g=mu*(1+cost*n/W)/(1+(1-t).sqrt())
            if r*C*g/F/(1-w*r)<A('.993'):
                qmax=qmax.max(g);return True
        if depth>=cap:
            if dbg:print('failure',k,rs,nodes,*[round(float(x),6) for x in (L,H,el,e,W,y)],flush=True)
            return False
        def step(l,h,ee,ef):return go(l,h,ee,ef,depth+1)
        if (H-L)*2/H>(e-el)/emax:
            m=(H+L)/2
            return step(m,H,el,e) and step(L,m,el,e)
        m=(el+e)/2
        return step(L,H,m,e) and step(L,H,el,m)
    out=go(R(0),Tmax,R(0),emax,0)
    s.rows=s.rows0
    if out:
        slope=r*C*qmax/F/(1-w*r)
        xinew=r*E/(F*(1-w*r)*(1-slope))
        D=s.mu/s.n*qmax*xinew
        print('passed',k,rs,nodes,*[round(float(x),10) for x in (xi,v,Tmax,qmax,slope,D)],flush=True)
    assert out and D*10**6<[196,136,99,69,46,33][k-10]
    if enhanced:
        # Verify the displayed bounds in the paper independently of formatting.
        j=k-10
        assert 1000*qmax < [7315,7908,8715,9442,9971,11218][j]
        assert 1000*slope < [991,993,991,989,993,989][j]
        assert D*10**6 < [68,45,19,10,9,3][j]
for k,rs in enumerate(['.0145','.0128','.0112','.0099','.0088','.0080'],10):
    attempt(k,rs)
print("Improved estimates using the radial and weighted line inequalities.")
for k,rs in enumerate(['.0165','.0145','.0125','.011','.010','.0085'],10):
    attempt(k,rs,enhanced=True)
