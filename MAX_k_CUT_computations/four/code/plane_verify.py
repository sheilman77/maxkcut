"""Directed proof of normal capacities and an upper measure for both inverse plane weights.

Run with Python 3.12 and python-flint 0.9.0. The proof checks its rational input table.
The optional nomination stage uses scipy in plane_float.py. No scipy computation is trusted.
"""
from flint import arb,ctx
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial,comb
from pathlib import Path
import sys,time,json
if not __debug__:raise RuntimeError('Run without -O')
HERE=Path(__file__).resolve().parent
ctx.prec=224

def ar(t):
    if isinstance(t,arb):return t
    t=Q(t)
    return arb(t.numerator)/t.denominator

def yceil(t):
    return int(t.upper().ceil().unique_fmpz())

def round_up(t,bits):
    return yceil(t*(1<<bits)) / ar(1<<bits)

def init(bits):
    global pi,sqrt2,sqrt3,rt2pi,phi0,a,sigma,theta,s,K,r,A,B,cs
    ctx.prec=bits;pi=arb.pi();sqrt2=arb(2).sqrt();sqrt3=arb(3).sqrt()
    rt2pi=(2*pi).sqrt();phi0=1/rt2pi
    a=1/(2*sqrt2);r=ar(1)/3;sigma=(1-r*r).sqrt();s=ar(3)/5
    theta=r.asin();K=((1-2/pi)/3).exp()/(sqrt3*sigma)
    # Real parts of 1+sin(z),1-sin(z) on the Bernstein ellipse of radius 4.
    assert theta*(1+ar(17)/8)/2<pi/2
    assert (theta*(1+ar(17)/8)/2).sin()*(theta*ar(15)/16).cosh() < 1
    assert K>ar("0.6912")
    A=ar(13)/20;B=ar(7)/20;cs=a/sqrt3

def phi(t):
    return phi0*(-t*t/2).exp()

def Phi(t):
    return (-t/sqrt2).erfc()/2

def H(t):
    # H here is phi(0)*H_a.
    return sqrt2*(t/4).erf()

@lru_cache(None)
def gauss(n,bits):
    assert bits==ctx.prec
    p=[]
    for j in range(n):
        x,w=arb.legendre_p_root(n,j,weight=True)
        y=((x+1)*theta/2).sin()
        p.append(((-ar(1)/4)/(1+y),(-ar(1)/4)/(1-y),w*theta/(4*pi)))
    return p,arb(0,8*theta*(ar(1)/16)**n)

def Phi2(x,y,n):
    p,err=gauss(n,ctx.prec);u=(x+y)*(x+y);v=(x-y)*(x-y)
    S=Phi(x)*Phi(y)
    for aa,bb,c in p:
        S+=c*(aa*u+bb*v).exp()
    return S+err

def mass_proof(T,c):
    # Prove 2 int_T^v H(u) phi(u)du >= c (Phi(v)-Phi(T))^2 for every v>=T.
    assert T>0 and c>1
    q=Phi(-T)
    def tail(x):
        return 2*sqrt2*(Phi2(-x,ar(0),36)-Phi(-x)/2)
    def h(x):
        return H(x)-c*(q-Phi(-x))
    # h' = phi(x)(exp(7*x^2/16)-c).
    v0=(16*c.log()/7).sqrt()
    if v0<=T:return "increasing"
    if h(v0)>0:return "positive"
    assert h(v0)<0
    if sqrt2-c*q<=0:
        assert 2*tail(T)-c*q*q>0
        return "infinity"
    assert sqrt2-c*q>0
    lo,hi=v0,v0+16
    assert h(hi)>0
    for _ in range(62):
        mid=(lo+hi)/2
        if h(mid)>0:hi=mid
        else:
            assert h(mid)<0
            lo=mid
    x=lo.union(hi)
    assert 2*(tail(T)-tail(x))-c*(q-Phi(-x))**2>0,(T,c,x)
    return "root"

def pure_proof(T,b):
    # H(v)>=b*(Phi(.5v)-Phi(1.25T-.75v)).
    assert T>0 and b>ar("0.8")
    assert H(ar(16))>b
    stack=[(T,ar(16),0)]
    m=0
    while stack:
        lo,hi,depth=stack.pop()
        mid=(lo+hi)/2;x=lo.union(hi)
        F=H(mid)-b*(Phi(mid/2)-Phi((5*T-3*mid)/4))
        D=phi0*(-x*x/16).exp()-b*(phi(x/2)/2+3*phi((5*T-3*x)/4)/4)
        if F>abs(D)*(hi-lo)/2:
            m+=1
        else:
            assert depth<=40,(T,b,lo,hi)
            stack.extend(((lo,mid,depth+1),(mid,hi,depth+1)))
    return m

def capacities(grid,nominate):
    init(224)
    path=HERE/f'plane_caps{grid}.json'
    if nominate:
        from plane_float import b_pure,c_mass
        pars=[(800000,1000000)]
        for j in range(1,3*grid+1):
            T=j/grid
            pars.append((int(10**6*b_pure(T))-8,int(10**6*c_mass(T))-8))
        path.write_text(json.dumps(pars,indent=1))
    pars=json.loads(path.read_text())
    assert len(pars)==3*grid+1 and pars[0]==[800000,1000000]
    tot=0
    for j,(b,c) in enumerate(pars[1:],1):
        assert isinstance(b,int) and isinstance(c,int)
        T=ar(j)/grid
        tot+=pure_proof(T,ar(b)/1000000)
        mass_proof(T,ar(c)/1000000)
    print("certified b,c",len(pars),"pure leaves",tot,flush=True)
    return pars

def p2(x,y,n):
    v=Phi2(x,y,n)
    u=phi(x)*Phi((y-r*x)/sigma)
    w=phi(y)*Phi((x-r*y)/sigma)
    return v,u,w

def scplane(t,z,n):
    # p=psi/phi0 and partial derivatives w.r.t. (t,z) where t=z-sqrt(2) w.
    x=cs*t;y=cs*(t-2*z)
    p,u,v=p2(x,y,n)
    for flip in range(2):
        r1,r2=(x,y) if flip==0 else (y,x)
        F,C,D=p2(r2-r1/2,-r1/2,n)
        h=(-3*r1*r1/8).exp()/2
        p+=h*F
        du=h*(-3*r1*F/4-(C+D)/2)
        dv=h*C
        if flip==0:u+=du;v+=dv
        else:u+=dv;v+=du
    assert p>0,(x,y,p)
    return 6*a*p,cs*(u+v)/p,-2*cs*v/p

def tilt(t,z,th,zh,n):
    # Return a positive upper envelope amplitude and the two slopes.
    # The quadratic term is bounded using a secant polynomial.
    p,dt,dz=scplane(t,z,n)
    assert p>0
    m=(t-z)**2/2+z*z
    d=1/(sqrt2*pi)*(-m/2).exp()/p
    bx=(z-t)/2-dt
    by=(t-3*z)/2-dz
    def slope(b):
        mid=b.mid()
        if abs(mid)<ar(1)/4096:return ar(0)
        return round_up(mid,24)
    x,y=slope(bx),slope(by)
    mult=(abs(bx-x)*th+abs(by-y)*zh).exp()
    amp=(d*mult).upper()
    return amp,x,y

def check_sanity():
    init(192)
    t,z=ar(0),ar(0)
    p,dt,dz=scplane(t,z,32)
    alpha=(-r).acos()/(pi*pi.sqrt())
    assert p.overlaps(alpha*sqrt2/(sigma*phi0))
    print('sanity psi/phi0',p,dt,dz)
    t,z=ar(1),ar(2);p,dt,dz=scplane(t,z,32)
    h=ar(1)/2**18
    a1=scplane(t+h,z,32)[0]
    a2=scplane(t,z+h,32)[0]
    assert abs((a1-p)/(p*h)-dt)<ar(1)/2**15
    assert abs((a2-p)/(p*h)-dz)<ar(1)/2**15

if __name__=='__main__' and len(sys.argv)>1 and sys.argv[1]=='caps':
    check_sanity();capacities(int(sys.argv[2]),True)
def mesh(parts):
    cells=[]
    for lo,hi,d in parts:
        assert lo<hi and d>0
        assert not cells or cells[-1][0]+cells[-1][1]==lo
        for i in range(lo*d,hi*d):cells.append((ar(2*i+1)/(2*d),ar(1)/(2*d)))
    return cells

def univar(x,h,b):
    # Exact exponential moments on [x-h,x+h] for e^{b(t-x)}.
    u=x+h;v=x-h
    p=(b*h).exp();q=1/p
    R=[]
    if b==0:
        for j in range(29):
            p*=u;q*=v
            R.append((p-q)/(j+1))
    else:
        c=1/b
        a0=arb(0)
        for j in range(29):
            a0=(p-q-j*a0)*c;R.append(a0)
            p*=u;q*=v
    S=[R[j+1]-x*R[j] for j in range(28)]
    U=[S[j+1]-x*S[j] for j in range(27)]
    return R[:27],S[:27],U

def mixrule(name,t):
    if name=='profile':
        return Q('0.2') if t < ar(1)/2 else Q('0.05') if t < ar(3)/2 else Q('0.005')
    return Q(name)

extra_profiles=[(p,h) for p in (30,40,50,60,70,80) for h in (40,50,55,60,65,70)]
profiles={'base' :'7/20','20':'1/5','50':'1/2','var':'profile'}
def calculate(pars,grid,fine=1,maxbits=896):
    from flint import arb_mat
    init(192)
    tx=mesh([(-24,-12,2*fine),(-12,-6,4*fine),(-6,0,8*fine),(0,3,grid),(3,6,8*fine),(6,12,4*fine),(12,24,2*fine)])
    zy=mesh([(0,5,8*fine),(5,8,4*fine),(8,14,2*fine)])
    M={tag:{x:arb_mat(27,27) for x in ('pure','mass','raw')} for tag in profiles}
    M['raw_bins']={str(j):arb_mat(27,27) for j in range(33)}
    M['mass_profiles']={f'{p},{h}':arb_mat(27,27) for p,h in extra_profiles}
    start=time.monotonic()
    for it,(t,th) in enumerate(tx):
        j=int((t-th).floor().unique_fmpz()) if t<0 else min(3*grid,int(((t-th)*grid).floor().unique_fmpz()))
        j=max(j,0)
        assert ar(j)/grid<=t-th or t<0
        b,c=pars[j]
        P=[];Qp=[]
        for z,zh in zy:
            m=(t-z)**2/2+z*z
            if m<96:n=18
            elif m<380:n=26
            else:n=40
            ctx.prec=192
            amp,x,y=tilt(t,z,th,zh,n)
            ctx.prec=maxbits
            # For q=7/32(dt²-2dt dz+3dz²), e^-q lies below its secant.
            qmax=ar(7)/32*(th**2+2*th*zh+3*zh**2)
            k=ar(7)/32*(1-(-qmax).exp())/qmax
            T,U,V=univar(t,th,x)
            Z,G,Hh=univar(z,zh,y)
            P.append([amp*(T[j]-k*V[j]) for j in range(27)]);Qp.append(Z)
            P.append([2*k*amp*a0 for a0 in U]);Qp.append(G)
            P.append([-3*k*amp*a0 for a0 in T]);Qp.append(Hh)
        D=arb_mat(P).transpose()*arb_mat(Qp)
        for label,rule in profiles.items():
            v=mixrule(rule,t)
            assert 0<v<=mixrule(rule,ar(0))<=Q(1,2)
            M[label]["raw"]+=D
            M[label]['mass']+=D*(1000000/ar((1-v)*b+v*c))
            M[label]['pure']+=D*(1000000/ar((1-v)*b))
        floor=max(t-th,ar(0))
        slab=min(32,int((8*floor).floor().unique_fmpz()))
        assert (slab==32 or t+th<=ar(slab+1)/8) and floor>=ar(slab)/8
        M['raw_bins'][str(slab)]+=D
        new=2/(floor/arb(2).sqrt()).erfc()-1
        for p,h in extra_profiles:
            den=ar((100-p)*(13*b+7*c))/2000000000+ar(p*h)/10000*new
            assert den>ar(2)/5
            M['mass_profiles'][f'{p},{h}']+=D*(1/den)
        if it%40==0: print("column",it,len(tx),time.monotonic()-start,flush=True)
    return M

def odd_fact(i):
    if i%2==1:return 0
    return factorial(i)//(2**(i//2)*factorial(i//2))

def pack(M,grid,fine,rule):
    init(896)
    data={'mass_mixture':str(mixrule(rule,ar(0))),'profile':rule,'pure_s':'3/5','degree':26,'T_grid':grid,'spatial_fine':fine,'rho':'-1/3'}
    assert 25**2*105*factorial(13)<2**64
    delta=Q(1,2**320);load=Q(1,2**256)
    # on t exterior, |t|<=sqrt(3) R. On z exterior, |z|<=R.
    tail=2/(ar(1-mixrule(rule,ar(0)))*(ar(4)/5)*K)*(-ar(13)/64*192).exp()
    for name,M0 in M.items():
        vals={}
        for i in range(27):
            for j in range(0,27-i,2):
                h=sum(((-1)**l*comb(i,l)*M0[l,i+j-l] for l in range(i+1)),arb(0))/sqrt2**i
                gauss=odd_fact(i)*odd_fact(j)
                if gauss:
                    h+=gauss*tail*2**((i+j)//2)
                q=Q(yceil(h.mid()*2**324),2**324)
                assert abs(ar(q)-h) < ar(delta),(name,i,j,h)
                q+=load*gauss
                vals[f'{i},{j}']=str(q)
        print(name,[float(Q(vals[j]))for j in ['0,0','1,0','0,2','2,0']])
        data[name]=vals
    return data

if __name__=='__main__' and len(sys.argv)>1 and sys.argv[1]=='plane':
    grid=int(sys.argv[2]);fine=int(sys.argv[3])
    assert grid==128 and fine==1
    check_sanity()
    caps=capacities(grid,False)
    mats=calculate(caps,grid,fine)
    for label,rule in profiles.items():
        print("Profile",label)
        data=pack(mats[label],grid,fine,rule)
        data['status']='PASS_DIRECTED_PLANE_GRAM_UPPER'
        data['whole_exterior_included']=True
        extra="" if label=="base" else "_"+label
        (HERE/f'plane_exact{grid}_{fine}{extra}.json').write_text(json.dumps(data,indent=1)+'\n')

    base=json.loads((HERE/'plane_exact128_1.json').read_text())
    base['raw_bins']={};base['mass_profiles']={}
    for j in ('raw_bins','mass_profiles'):
        # rule=1/2 gives lower bound (1-rule)*.8=.4
        d=pack(mats[j],grid,fine,'1/2')
        for k in mats[j]:base[j][k]=d[k]
    (HERE/'plane_extra.json').write_text(json.dumps(base,indent=1)+'\n')
