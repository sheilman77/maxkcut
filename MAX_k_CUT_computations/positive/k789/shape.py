"""Balanced global reduction for seven, eight and nine labels.
Usage: python3 shape.py ENDPOINT [DEGREE_FOLDER [RADIAL_FOLDER]].
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
DEGREE = Path(sys.argv[2]) if len(sys.argv)>2 else HERE.parent/'degree'
RADIAL = Path(sys.argv[3]) if len(sys.argv)>3 else HERE.parent/'k56'
sys.path[:0]=[str(DEGREE),str(RADIAL)]
from envelope import *
from perimeter import perimeter_rules
from types import SimpleNamespace
from functools import cache

NAMES = {7:'seven', 8:'eight', 9:'nine'}
WIDTHS = {7:'a3', 8:'e2', 9:'y2'}
# k, lower cutoff, negative price cap, slope, first/last grid indices,
# reciprocal mesh, capped-price flag
TABLES = {
    'x7':(7,'-.05','.845','.975',0,875,500,True),
    'z7':(7,'-.55','.87','1.01',160,840,500,False),
    'x8':(8,'-.05','.838','1.02',0,1750,1000,True),
    'c108':(8,'-.60','.87','1.08',220,790,500,False),
    'x9':(9,'-.05','.838','1.05',0,1750,1000,True),
    'c115':(9,'-.65','.87','1.15',245,790,500,False),
}

def load_table(k,table,ll,hh,flex):
    n,mu,*_ = reference(k)
    kl,xs,a0s,a1s,low,high,tick,small = TABLES[table]
    assert kl == k and tick in (500,1000) and ll < 1000 < hh
    x0,a0,a1 = map(R,(xs,a0s,a1s))
    assert a1 > x0+phi(x0)/Phi(x0) and a1 < 2*a0
    be = {}
    for j,line in enumerate((ENDPOINT/NAMES[k]/'entry'/(table+'.log')).read_text().splitlines(),low):
        K,level,xx,cap,a,i,h,bt = line.split()
        assert int(K)==k and level=='0' and (xx,cap,a)==(xs,a0s,a1s)
        assert int(i)==j and int(h)==j+1 and j<high
        price = a1
        if small and j*2 < tick:
            price = price.min(a0/(1-R(j).union(R(j+1))/tick))
            assert price > a1/2
        for t in range(j*1000//tick,(j+1)*1000//tick):
            be[t] = R(bt),price
    assert len(be) == (high-low)*1000//tick
    e = 2*Phi(x0)**k/mu
    ep = e/(k*phi(x0))+R('1e-20')
    if flex:
        assert not small
        ep += e*n/k*a1*R(flex)/20*min(hh-1000,1000-ll)/1000
    return be,ep,(e*n/k*a1 if small else R(0))

@cache
def raw(k,table):
    return load_table(k,table,0,1700,0)

@cache
def trial(k,table,i,first,last):
    be,ep,e1 = raw(k,table)
    kl,_,_,_,low,high,tick,_ = TABLES[table]
    emin,emax = low*1000//tick,high*1000//tick
    target = R(0)
    for st in range(first,last+1):
        il = 1000+(i-1000)*st//20
        ih = 1000-((999-i)*st//20)
        if il < emin or ih > emax:
            continue
        bt = be[il][0]
        for x in range(il+1,ih):
            bt = bt.min(be[x][0])
        j = R(st)/20
        target = target.max((bt-e1)*j*j-(j-1)**2)
    assert target > 0,(i,table,first,last)
    return target

def stage(k,ll,hh,table,j0,flex,profiles):
    n,mu,F,m,*_ = reference(k)
    _,ep,_ = load_table(k,table,ll,hh,flex)
    assert 0 < j0 <= 80 and flex >= 0
    A0,C0 = profiles[0]
    data = []
    for i in range(ll,hh):
        first,last = (j0,80) if i < 1000 else (10,j0+flex)
        data.append((i,trial(k,table,i,first,last)))
    lo,hi = ll,hh
    V = R(1)
    for A,C in profiles:
        if not all(F*B-C > 0 for i,B in data):
            continue
        bound = A+F*ep
        vmin = R(0)
        l,u = 10000,0
        for i,B in data:
            L = F*B-C
            d = min(abs(i-1000),abs(i-999))
            if L*d**2/1000000 > k*bound:
                continue
            l,u = min(l,i),max(u,i+1)
            vmin = vmin.max(bound/L)
        assert l < 1000 < u
        lo,hi = max(l,lo),min(u,hi)
        V = V.min(vmin)
    xi = (A0+C0*V)/F
    for A,C in profiles:
        xi = xi.min((A+C*V)/F)
    assert lo < 1000 < hi and V < 1
    return lo,hi,V,xi

from radial_profile import result as radial
ROWS={7: '0.68074 0.94619 1.8835 10.10438 -0.16992 -0.16738 1.12107 3.21945 0.0015031 0.0078317 1.122',
      8: '0.73702 0.99421 1.9388 10.69547 -0.13474 -0.17338 1.19374 3.31633 0.0012580 0.0070321 1.19',
      9: '0.81081 1.06599 1.92944 11.1407 -0.23022 -0.15035 1.25636 3.44386 0.0009705 0.0057738 1.25'}
from maxgap import result as improved
DET={7: ['0.67424 0.9286 1.85109 9.71561 -0.16359 -0.17874 1.12996 2.90368 0.0016063 0.0087438 1.122',
      '0.73653 0.96629 1.97008 11.67555 -0.14708 -0.14258 1.12384 3.05701 0.0016142 0.0075664 1.122',
      '0.79084 1.00154 2.18122 25.63245 0.0623 -0.096 1.13174 3.20022 0.0016333 0.0064956 1.122'], 8: ['0.74428 1.0139 1.88829 10.50843 -0.16775 -0.16948 1.19147 3.06619 0.0012238 0.0069302 1.19',
      '0.79803 1.05388 1.97069 12.57904 -0.25794 -0.11272 1.2077 3.19923 0.0012403 0.0063099 1.19',
      '0.86479 1.09908 2.22863 26.79275 -0.0297 -0.07676 1.22035 3.37644 0.0012430 0.0051613 1.19'], 9: ['0.82658 1.07392 1.96238 11.85153 -0.15551 -0.15014 1.26536 3.25237 0.0009688 0.0050256 1.25',
      '0.87415 1.11855 2.05087 13.81637 -0.17197 -0.11422 1.27272 3.37236 0.0009886 0.0050143 1.25',
      '0.93835 1.17528 2.23354 29.17339 0.01741 -0.06816 1.27008 3.54398 0.0009844 0.0041118 1.25']}
def inputs(k,rho):
    n,mu,F,m,*_ = reference(k)
    A,B,I = radial(k,rho,ROWS[k].split())
    profiles=[(A,B)]
    mx = int((1000*k*phi((1-2/R(k)).erfinv()*SQ2)/m).upper().ceil().unique_fmpz())
    lo,hi,V,xi = stage(k,0,mx,'x'+str(k),20,0,[(I,R(0))])
    print('initial',lo,hi,V.str(6),xi.str(6))
    table = {7:'z7',8:'c108',9:'c115'}[k]
    for j0,flex in [(24,4),(48,15)]:
        lo,hi,V,xi = stage(k,lo,hi,table,j0,flex,profiles)
        print('length',lo,hi,V.str(6),xi.str(6))
    assert lo>=800
    profiles=[]
    for a in DET[k]:
        profiles.append(improved(k,rho,a.split())[:2])
    for _ in range(2):
        lo,hi,V,xi=stage(k,lo,hi,table,48,15,profiles)
        print('refined',lo,hi,V.str(6),xi.str(6))
    e = (k*V).sqrt()*(1+R(hi)/1000)*n/(k*(1-xi))
    _,ep,_=load_table(k,table,lo,hi,15)
    for A,C in profiles:
        imax=R(0)
        for i in range(lo,hi):
            z=trial(k,table,i,48,80) if i<1000 else trial(k,table,i,10,63)
            l=F*z-C
            assert l>0
            imax=imax.max((1+R(i+1)/1000)**2/l)
        e=e.min(n*((A+F*ep)*imax/k).sqrt()/(1-xi))
    return lo,hi,V,xi,e,profiles


from math import factorial
def refined(k,rho,xi0):
    n,mu,F,m,lam,A2,A3,A4,A5=reference(k)
    p=R(n)/k
    L=R('1.17')
    r=R(rho)
    c=lam/(n*p)
    theta=L*p.sqrt()/c
    a=mu/n
    u=R(".9")
    V=4*phi(R(0))*p.sqrt()/(1-u*u).sqrt()
    chi=integrate(lambda x,z:k*x**3*phi(x)*Phi(x)**n)
    A=(k*(n+2)*chi-3*(n*n+2*n+2)*mu)/(6*n*(n-2)*(n-1))
    B=((2*n**2+4*n-1)*mu-n*k*chi)/(2*n*(n-2)*(n-1)*k)
    assert A>0 and B<0 and 0<r<R('.1')
    assert 1-1/R(k)-F-A2-A3>0
    xi=R(xi0)
    profiles=[]
    q=k-2
    bound=R(k*n)*SQ2*phi(R(0))**(k-1)/(R(q)/(2*k)).sqrt()
    vol=R(q).sqrt()*R(q)**(q-1)/factorial(q-1)
    for ss in ('0','.6','.8','1','1.1','1.2'):
        s=R(ss)
        dmax=SQ2*k*s/(2*q)
        integ=s**2/2*dmax**2*(R(k)*s/(2*q))**(q-1)*factorial(q-1)/factorial(q+3)
        first=bound*vol*integ
        second=(2 if s>0 else 1)*k*p*tail((theta-s)/p.sqrt())
        v=(R(1+(q-1)**2)-R((q-2)**2)/k)/(q*q)
        t=(theta-s)/v.sqrt()
        assert t>0 and v>0
        second=second.min(k*n*v*(2*R(q)/(q-1)*tail(t)-t*(phi(t)-t*tail(t))))
        e=c*(first+second)
        C0=2*(L*p.sqrt()-a)-s*c
        for q0 in (25,35):
            def raw(z):return R(2)**R(z)*(R(q0)/2).gamma_upper(R(n)/2+R(z))/(R(n)/2).gamma()
            e3=-2*B*SQ2*(raw('1.5')-q0*raw('.5'))
            assert -2*B*q0-a>0 and e3>0
            eps=R('.02')
            C=C0+r*(2*(R('1.61')-L)*p.sqrt()-2*B*q0-a)+r*r*V/u**4+eps
            E=e+r*e3+V*r**4*(1-1/R(k)-F-A2-A3)/(eps*u**4)
            den=(1-r)*F-r*C*mu/(1+(1-xi).sqrt())
            assert den>0 and E>0 and C>0
            profiles.append((r*E/den,r*C*mu/den,r/den))
    return profiles
def sharp(n,T,coeff,parallel):
    l=loss(n,T)
    best=R(1)
    for d,c,u in coeff:
        best=best.min(d+c*l+u*parallel)
    return best
def loss(n,T):
 y=(T*(n-1)/n).sqrt()
 if y<1:
    return 1-((1-y).sqrt()+(n-1)*(1+y/(n-1)).sqrt())/n
 return T/(2*n)

def width(k,data,rho,panels=20,steps=85):
    n,mu,F,m,*_ = reference(k)
    lo,hi,V,xi,emax,profiles = data
    assert 0 < xi < 1 and V > 0 and emax > 0 and emax*emax < R(n)/k
    p,r = R(n)/k,R(k)/(k-2)
    Y = n*n*2*(1-(1-xi).sqrt())
    J = (1+(1-xi).sqrt())/2
    row = json.loads((ENDPOINT/NAMES[k]/'final'/'tables'/(WIDTHS[k]+'.json')).read_text())
    h,d0,b0 = map(R,row['parameters'][:3])
    K,G = [R(row['coeffs'][str(k)][q]) for q in ('K','D')]
    assert h*h+d0*d0 < 1 and h > 0 and d0 > 0 and K > 0 and G*p*p > K/k
    T0 = ((Y/(K*h))**2).max(Y/K).max(Y*emax/(K*d0))
    T1 = R(0)
    xi1=R(0)
    coeff=refined(k,rho,xi)
    st=SimpleNamespace(k=k,n=n,p=p,mu=mu,U=R(1),z=R(0),rows=[(h,d0,b0,K,G,'w')])
    if k==7:
        row2=json.loads((ENDPOINT/'seven/final/tables/a1.json').read_text())
        h2,d2,b2=map(R,row2['parameters'][:3])
        K2,G2 = [R(row2['coeffs']['7'][q]) for q in ('K','D')]
        assert h2*h2+d2*d2 < 1 and h2>0 and d2>0 and K2>0 and G2>0
        st.rows.append((h2,d2,b2,K2,G2,'a1'))
    for i in range(panels):
        el,e = emax*i/panels,emax*(i+1)/panels
        T = T0
        assert e*e<p
        w=e/p.sqrt()
        vcoef=(1/(1+(1-w).sqrt())**2*(k-1)+1/(1+(1+w/(k-1)).sqrt())**2)/k
        vcoef=vcoef/(k*p*p)
        v0=(xi/(1+(1-xi).sqrt()))**2
        local_coef=[]
        for A,B in profiles:
            local_coef.append((n*n*(A+B*v0)/(F*J),B*vcoef*n*n/(k*F*J)))
        for step in range(steps):
            best = T
            loss1=mu*(loss(n,T)+v0/2)
            l=(1-xi).sqrt()*(1-w).sqrt()
            parallel=F*(v0+vcoef*e*e)+2*mu/n*(1-l)*loss1+loss1**2/p
            x=xi.min(sharp(n,T,coeff,parallel))
            new=[(2*n*n*x/(1+(1-x).sqrt()),R(0))]
            if T<r*el*el:
                T=x=R(0)
                break
            t=R(1).min(h/(T-el*el).sqrt()).min(d0/e)
            assert t>0
            beta=t*(G*p*p-K/k)
            for d,c in new+local_coef:
                a = k*(c-beta)
                val = (d+a.max(0)*e**2+a.min(0)*el**2)/(t*K)
                best = best.min(val.max(0))
            for dd in (92,97,99):
                lower=T*dd/100
                if not lower < best: continue
                for t,beta,*_ in perimeter_rules(st,T,e,el,lower):
                    for d,c in new+local_coef:
                        a=k*(c-beta)
                        val=(d+a.max(0)*e**2+a.min(0)*el**2)/t
                        best=best.min(val.max(lower))
            if not best < T-R('1e-8'):
                break
            T = best.upper()
            if not T > R('.0001'):
                break
        T1 = T1.max(T)
        xi1=xi1.max(x)
    return T1,xi1

def finish(k,rho):
    n,mu,F,m,*_ = reference(k)
    data = inputs(k,rho)
    _,_,V,xi,e,_ = data
    T,xi = width(k,data,rho)
    y = (T*(n-1)/n).sqrt()
    assert 0 < y < 1
    Rmin = ((1-y).sqrt()+(n-1)*(1+y/(n-1)).sqrt())/n
    D = F*(1-Rmin*(1-xi).sqrt())
    N = (F*(1-Rmin*Rmin)).sqrt()
    print(k,rho,'v,xi,e,T,D,N:',*[x.str(7) for x in (V,xi,e,T,D,N)],flush=True)
    assert T < R('.005') and D < R('.00015')

if __name__=='__main__':
    ENDPOINT = Path(sys.argv[1])
    for k,rho in [(7,'.035'),(8,'.029'),(9,'.024')]:
        finish(k,rho)
    print('All checks passed.')
