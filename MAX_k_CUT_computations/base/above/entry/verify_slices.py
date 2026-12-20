"""Directed certificate for the slice estimates in Simplex_16_plus.tex, python-flint 0.9.0."""
from flint import arb as R, acb, ctx
import sys, csv
ctx.prec=128
sqrt2=R(2).sqrt()
sqrt6=R(6).sqrt()
norm=1/(2*R.pi()).sqrt()
def phi(z):return norm*(-z*z/2).exp()
def Q(z):return (z/sqrt2).erfc()/2
def sq(z):return z*z
def upper(z,places=8):
    assert z.is_finite()
    m=10**places
    n=int((z*m).upper().ceil().unique_fmpz())
    if places==12:assert z*m>n-1
    from decimal import Decimal
    assert Decimal(str(n/m))*m==n
    return n/m

def moments(k,t):
    n=k-1; e=1/R(n); b=(1-e).sqrt(); a=(1+e).sqrt()
    def inte(f,end=R(14)):
        def f1(z,analytic):return k*phi(z)*Q(-z)**n*f(z*a)
        r=acb.integral(f1,-14,end,rel_tol=R('1e-23'),abs_tol=R('1e-23')).real
        assert r.is_finite() and r.rad()<R('1e-17')
        return r+R(0,'1e-27') # Gaussian tail outside [-14,14] for all integrands
    raw=[R(1)]+[inte(lambda x:x**j) for j in range(1,7)]
    m=raw.copy()
    for j in range(2,7):
        # deconvolve monomials through x-e D
        from math import comb, factorial
        m[j]=raw[j]-sum(comb(j,i)*m[j-i]*e**(i//2)*factorial(i)/(2**(i//2)*factorial(i//2)) for i in range(2,j+1,2))
    # Q(Y), Y Q(Y), Y^2 Q(Y) and phi(Y), Y phi(Y), Y^2 phi(Y)
    f=[inte(lambda x:x**j*phi(x/b)/b) for j in range(3)]
    p=[inte(lambda x:x**j*Q(x/b)) for j in range(3)]
    M=1+e/b**2
    pp=[p[0],p[1]+e*f[0],p[2]-e*p[0]+e*(1+M)*f[1]]
    ff=[f[0],M*f[1],M**2*f[2]-e*M*f[0]]
    stop=inte(lambda x:t-x,t/a)
    return [v/a**j for j,v in enumerate(raw)],m,pp,ff,stop

def run(k):
    assert 92<=k<=1000
    n=k-1
    t=R('2.10') if k<161 else R('2.30') if k<301 else R('2.55') if k<601 else R('2.75')
    s=t+R('.20');u=t+R('.35'); cap=R('1.12')/k
    raw,m,p,f,stop=moments(k,t)
    mu,nu,xi,om=raw[1:5]
    F=mu**2/n
    A=(k*(n+2)*xi-3*(n*n+2*n+2)*mu)/(6*n*(n-2)*(n-1))
    B=((2*n*n+4*n-1)*mu-n*k*xi)/(2*n*(n-2)*(n-1)*k)
    A3=A*(xi-3*mu)-B*mu
    c=n*(m[2]-1)/(sqrt2*k*(n-1))
    r=(R(k)*(n-1)).sqrt()*c/n
    d=(m[3]-3*m[1])/(sqrt6*k)
    assert d>0 and c>0 and m[1]>t
    F0=lambda y:phi(y)-t*Q(y)
    # Centered conditional moments
    var=2*(f[1]-t*f[0]-t*p[1]+t*t*p[0]+F0(t)*stop)-(m[1]-t)**2/k
    assert var>0
    # extra phi(Y) moment deconvolution 
    e=R(1)/n; b=(1-e).sqrt(); a=(1+e).sqrt()
    F3=acb.integral(lambda z,aa:k*phi(z)*Q(-z)**n*(z*a)**3*phi(z*a/b)/b,-14,14,
                    rel_tol=R('1e-23'),abs_tol=R('1e-23')).real+R(0,'1e-27')
    M=1+e/b**2
    f.append(M**3*F3-3*e*M*f[1])
    g2=(1+s*s)*(p[2]-2*s*p[1]+s*s*p[0])+f[3]-4*s*f[2]+5*s*s*f[1]-2*s**3*f[0]
    assert g2>0
    V=R(n+1)/(n+1-t*t); R0=t*n*r/(n+1)
    H=V
    Hrad=R(3*n)
    tailrad=2/Hrad.sqrt()*n*(n+2)*R(3)**(R(n)/2+2)*(-Hrad/3).exp()
    cross=2*V*t*n/(n+1)*c/(n*sqrt2)
    cross0=m[3]-2*m[1]-t*(m[2]-1)+tailrad
    cross1=Hrad-n+2+t*t/3
    J=R(n)/(2*(n-2*s*s))
    K=R(n)/(n-3*u*u)
    from math import comb
    mR=lambda j:sum(comb(j,i)*(-u)**(j-i)*m[i] for i in range(j+1))
    R3=mR(3); R6=mR(6)
    C=2*p[0]-1/R(k)+V*(var+R0**2)+cross*cross0-n*r*r/(n+1)+J*g2
    C+=k*d*d-A3+2*K*(cap*R6-R3*R3/k)/6
    # triangle + Young: (a+b+c)^2 <= 2a^2 + 5/2 b^2 +10 c^2
    Bdisp=K*R('2.5')*(3*(1+u*u))**2/6
    Bmass=K*10*(3*u+u**3)**2/6
    D=2*d/sqrt6
    def gradient(y,positive,low):
        u0=phi(y)
        w=Q(y); fp=u0-t*w
        g1=2*(fp-(F0(t) if low else R(0)))-2*sq(y-t)*u0
        g2=2*(y-s)*((1+s*s)*w+(y-2*s)*u0)-sq(sq(y-s))*u0
        r0,rp=((y-u)*sq(y-u),3*sq(y-u)) if positive else (-u**3,R(0))
        return -2*u0+H*g1+J*g2+D*(rp+6*u*y-(3+3*u*u))+2*K/3*(cap*r0-R3/k)*rp-2*sqrt2*n*c*y
    # y<=-10 or y>=10
    assert (10+s)**4*phi(R(10))<R('1e-14')
    assert 2*sqrt2*n*c > 2*J*(1+s*s)+D*6*u
    negfar=2*H*(t+F0(t))+2*J*s*(1+s*s)+D*(3+3*u*u)+R('1e-10')
    assert (40-u)**3*cap/2>R3/k and 2*K/3*(cap/2)*3*(40-u)**5/40>2*sqrt2*n*c+1
    assert 3+3*u*u<60*u
    L=negfar.max(R(1))
    minstep=20
    for j in range(-10*minstep,40*minstep):
        y=R(R(2*j+1)/(2*minstep),R(1)/(2*minstep))
        gy=gradient(y,j>=0,R(j)/minstep<t-R("1e-20"))
        assert gy.is_finite()
        L=L.max(-gy)
    L+=2*H*(m[1]-t)/k+cross*cross1
    # exact fourth order reference and selected fourth-order test
    A2=c*c*k*(n-1)/n
    from flint import arb_mat
    g11=R(24*n*(n-1)*(n*n+1))/k**3
    g12=R(24*n*n*(n-1))/k**2
    g22=R(4*(n+4)*n*(n-1))/k
    g23=R(12*n*(n-1))/k
    g33=R(6*n*(n-1)*(n+3))/k
    G=arb_mat([[g11,g12,g12],[g12,g22,g23],[g12,g23,g33]])
    b4=arb_mat([[om-6*nu+3],[-2*(nu-1)],[-2*(nu-1)]])
    A4=(b4.transpose()*G.inv()*b4)[0,0]
    even6=R('0.5')-1/R(k)-A2-A4
    h=R('4.1'); lip=4*h**3-12*h
    trunc=k*((h**3-3*h)*phi(h)-(h**4-6*h*h+3)*Q(h)-lip*(phi(h)-h*Q(h)))
    a4=m[4]-6*m[2]+3
    assert a4>0 and even6>0 and trunc>0
    tail=(A4-(a4*a4-2*a4*trunc)/(24*k))/n+R('0.5')/n**2+even6/n**3
    L+=2*a4*lip/(24*k*n)
    assert tail>0
    return dict(k=k,mu=upper(mu,12),F=upper(F,12),C=upper(C),L=upper(L,5),disp=upper(Bdisp,4),mass=upper(Bmass,4),tail=upper(tail),A3=upper(A3,12),A2=upper(A2,12),m2=upper(m[2],12),H=upper(H),V0=upper(var),R3=upper(R3),R6=upper(R6))
if __name__=='__main__':
    for i,k in enumerate(range(int(sys.argv[1]),int(sys.argv[2])+1) if len(sys.argv)>1 else range(92,1001)):
        r=run(k)
        if not i:
            file=csv.DictWriter(sys.stdout,fieldnames=r.keys())
            file.writeheader()
        file.writerow(r);sys.stdout.flush()
