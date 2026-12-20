"""Directed cross-term estimate for the local simplex comparison.
Usage: python certify_cross.py 14 15
"""
from flint import acb as C, arb as T, ctx
from fractions import Fraction as F
from functools import lru_cache
import sys
if not __debug__:raise RuntimeError("Enable assertions")
ctx.prec=100
def rat(x):
    if isinstance(x,T):return x
    x=F(x)
    return T(x.numerator)/x.denominator
p0=1/(2*T.pi()).sqrt()
sq=T(2).sqrt()
def phi(z):return p0*(-z*z/2).exp()
def Phi(z):return (-z/sq).erfc()/2
def lam(z):return phi(z)/Phi(z)
def L(z):
    q=lam(z)
    return q*(q+z)
def J(z):
    q=lam(z)
    return q*((q+z)*(2*q+z)-1)
def common(k):
    n=k-1
    assert 10<=k<=17
    def integ(j):
        return C.integral(lambda z,an:k*z**j*phi(z)*Phi(z)**n,-14,14,abs_tol=T('1e-17'),rel_tol=T('1e-16')).real+T(0,rat('1e-28'))
    mu,nu=integ(1),integ(2)
    assert mu>1 and nu>2
    return n,1/T(n*n-1).sqrt(),mu,nu,(nu-1)*k/(n*(n-1))
def val(k,U,R,t,base=25):
    n,a,mu,nu,D=common_cached(k)
    q0=R
    y0=q0/(k*U)
    assert R<=80 and R>=q0 and a*U<1 and q0*a*a/2<1 and (R-q0)*a*a/2<1
    def H(z,an):
        y=z+a*y0
        p=Phi(y).log(analytic=an)
        q=lam(y)
        C2=(Phi(z-a*U).log(analytic=an)-p+a*(U+y0)*q)/(U+y0)**2
        A=p-a*y0*q+C2*y0**2
        return (k*A+C2*q0).exp()*(1+C2*(Rglobal-q0))
    def integ(f):
        return C.integral(lambda z,an:H(z,an)*f(z+a*t),-3,12,
          rel_tol=T('1e-13'),abs_tol=T('1e-15')).real+T(0,rat('1e-24'))
    out=[]
    for Rglobal in (T(0),R):
        q=2*n**3*(mu/n**2-D*t/n**2-a*integ(L))
        d=2*n**3*(a*a*integ(J)-D/n**2)
        assert q.is_finite() and d.is_finite()
        out.append((q,d))
    return out
common_cached=lru_cache(None)(common)

# Entries are lower-degree-to-higher, denominator 10^6 except constant term.
SL={10:((24371,-234022,3437),(-248323,-225908,3667)),
    11:((24962,-230538,3317),(-207455,-223970,3472)),
    }
def cubics(k,U='6.13',M='5.62',R=None,nodes=60):
    if R is None:R=2*k+39
    U,M,R=map(rat,(U,M,R))
    assert U>0 and M>0
    co=[[T(0)]+[T(j)/10**6 for j in row] for row in SL[k]]
    best=[T(-1000),T(-1000)]
    for c in co:assert c[3]>=0 and c[2]+3*M*c[3]<0
    for j in range(nodes):
        l=-U+(M+U)*j/nodes;h=-U+(M+U)*(j+1)/nodes
        t=(l+h)/2
        for i,(q,d) in enumerate(val(k,U,R,t)):
            c=co[i]
            for x in (l,h):
                b=q+d*(x-t)-x*(c[1]+x*(c[2]+x*c[3]))
                best[i]=best[i].max(b.upper())
    for i,v in enumerate(best):
        co[i][0]=T(int((v*10**6).upper().ceil().unique_fmpz())+1)/10**6
        assert co[i][0]>v
    return co

INTERCEPTS={11:(6930,2035190),10:(46540,2237120)}
def verify_curves(k):
    rows=cubics(k)
    for row,j in zip(rows,INTERCEPTS[k]):
        assert row[0]<T(j)/10**6
    print("Verified score curves for k =",k,flush=True)
def check(k,ell,b,x,bound,B1='.14',B2='.02',W='4.12',factor='1',depth=32):
    n,a,mu,nu,D=common_cached(k)
    A0,d,x,bound,h,j,W,factor=map(rat,(ell,b,x,bound,B1,B2,W,factor))
    assert d>=0 and h>=0 and j>0 and factor>0
    M,U,R=rat('5.62'),rat('6.13'),T(2*k+39)
    p=T(k)/n
    s=p.sqrt()
    N=n-1;la=n*(nu-1)/(n-1)
    assert A0+d*(N+6-R)>0
    # B(c) >= 0, (u-m) B((m+u/n)/s) nonincreasing in m for every u in [0,M].
    assert 4*j>h*h and 1-h*s*M-(h-j*s*M)**2/(3*j)>0
    c0,cR=[[T(b0)/10**6]+[T(z)/10**6 for z in row] for b0,row in zip(INTERCEPTS[k],SL[k])]
    def B(c):return 1+c*(h+c*j)
    def cap(u,v):
        # Secant slope of (sx-x0)_+^2, nondecreasing in each argument.
        y=(s*u-x).max(0);t=(s*v-x).max(0)
        out=s*(y+t)
        if u>v:out=out.min(y*y/(u-v))
        elif v>u:out=out.min(t*t/(v-u))
        return la*out
    def check_box(l,r,lo,hi,num):
        nonlocal count
        count+=1
        if lo>r or lo+l>2*W or hi< -n*r:return True
        u=l.union(r);v=lo.union(hi)
        # Lower and upper radius bounds, using all remaining coordinates in [-U,u].
        qlo=(u*u+v*v+(u+v)**2/(k-2)).lower().max(0)
        qhi=(u*u+v*v+(k-2)*u*U+(u+v)*(U-u)).upper().min(R)
        if qlo>qhi:return True
        du=(u+v)/2;dv=(u*u+u*v+v*v)/3;dw=du*(u*u+v*v)/2
        def av(t):return t[0]+du*t[1]+dv*t[2]+dw*t[3]
        h0=av(c0);hR=av(cR)
        Bv=B((u+v/n)/s)*factor/s;Bu=B((v+u/n)/s)*factor/s

        def slab(ql,qh,left=6):
            M=Bu
            # m >= -u/n, and q <= u^2+v^2+(k-2)mU+(u+v)(U-m).
            if l>hi:
                f=(ql-u*u-v*v-(u+v)*U)/((k-2)*U-u-v)
                m=(-r/n).max(lo).max(f.lower())
                if m>r:return True
                z=(r-m)*B((m+u/n)/s)*factor/(s*(l-hi))
                M=M.min(z)
            Z=h0+d*p*(Bv*v*v+M*u*u)+cap(r,hi)
            def test(q):return Z+(hR-h0)*q/R+(A0+d*(N+6-q))*(Bv+M)<bound
            if test(ql) and test(qh):return True
            if not left or qh-ql<r-l or not l>hi:return False
            mid=(ql+qh)/2
            return slab(mid,qh,left-1) and slab(ql,mid,left-1)
        if slab(qlo,qhi):return True

        if num>=depth:
            print('unresolved',float(l),float(r),float(lo),float(hi),flush=True)
            return False
        if r-l>hi-lo:
            m=(l+r)/2
            return check_box(l,m,lo,hi,num+1) and check_box(m,r,lo,hi,num+1)
        m=(lo+hi)/2
        return check_box(l,r,lo,m,num+1) and check_box(l,r,m,hi,num+1)
    count=0
    result=check_box(T(0),M,-U,M,0)
    print(k,ell,b,x,bound,'boxes',count,result,flush=True)
    assert result
    return count
TESTS={11:('.69','.012','3.88','2.15'),10:('.715','.012','3.78','2.39')}
if __name__=='__main__':
    for k in map(int,sys.argv[1:] or TESTS):
        verify_curves(k)
        check(k,*TESTS[k])

