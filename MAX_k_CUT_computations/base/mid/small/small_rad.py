from small_coeff import *
def tang2(k,M,U,R2,m=12):
    n=k-1
    mu,nu,_=common(k)
    a=1/R(n*n-1).sqrt();r=1/R(n)
    b=a*U
    def h(z):
        return a*a*sum((2*m-2*i+1)*L(z-i*b/m)for i in range(1,m+1))/(2*m*m)
    def H(z):
        x=R2*h(z)
        return Phi(z)**k*(-x).exp()*(1+wgt*x)
    I=mu/n
    J=(nu-1)*k/(n*(n-1))
    def val(t):
        w=a*t
        assert abs(w)<a*U
        p=integ(lambda z:H(z)*L(z+w))
        q0=2*n**3*(r*I-r*r*t*J-a*p)
        q=integ(lambda z:H(z)*B(z+w))
        q1=2*n**3*(a*a*q-r*r*J)
        return q0-q1*t,q1
    wgt=0
    alpha=num('1.034')*2*n**3*a*integ(lambda z:H(z)*h(z)*L(z))
    beta=2*n**3*a*a*R2*num('.31')*integ(lambda z:H(z)*h(z))
    assert alpha>0 and beta>0
    grid=list(range(-24,25))
    def intersect(A,B):
        u,v=A;x,y=B
        assert v>y
        return (x-u)/(v-y)
    out=[]
    for wgt in (0,1):
        pts=[val(num(i)/4)for i in grid]
        z=[intersect(a,b)for a,b in zip(pts,pts[1:])]
        assert all(a<b for a,b in zip(z,z[1:]))
        # The extreme supporting lines apply on the two outer rays.
        def score(t):
            return min((a+b*t).upper()for a,b in pts)+wgt*R2*alpha
        q=[(t,score(t))for t in [-U,*z,M]]
        out.extend(q)
    return alpha,beta,out


def centered(k,R2,alpha,eta,new=True,debug=False):
    n=k-1
    s=(R(k)/n).sqrt()
    r1=num('.0151' if k==16 else '.0107')
    r2=num('.148' if k==16 else '.129')
    N=n-1
    w=1-eta*(n-1)
    d=alpha*s/(2*w)
    def test(l):
        h=l+d*(R2-N-6)
        bnd=1/h+(d*num('.014')*R(2*N+4).sqrt()+d*d*(6*N+20)*num('1.014')/l)/(h*h)
        if new:
            tail=1/h+(d*num('4.3')+d*d*150/l)/(h*h)
            return num('.975')*bnd+(num('.23')*r2+num('1.3425')*r1)*tail<1
        return num('1.07')*bnd+num('1.3425')*r1/l<1
    lo=R(0);hi=R(3)
    for _ in range(28):
        t=(lo+hi)/2
        if test(t):hi=t
        else:lo=t
    assert w>0 and hi>0 and test(hi) and R2>N+6 and r1>0 and r2>0
    if debug:print(float(d),float(r1),float(r2))
    return 2*hi/s
def rad(k,M,W,U,R2,ratio=num('.8'),tau=num('1.88'),debug=False):
    n=k-1
    mu,nu,ranks=common(k)
    s=(R(k)/n).sqrt()
    m=mu*s
    la=n*(nu-1)/(n-1)
    al,bt,q=tang2(k,M,U,R2)
    eps,p=bad(k,M,W,U,R2)
    eta=eps/tau
    assert eta*n<1 and 2-tau-eps>0
    c3=min(centered(k,R2,al,eta,new).upper() for new in (True,))
    out=[]
    for aa in range(75,201):
        curve=num(aa)/1000
        if not curve>5*al*s*s:continue
        X=max((y+curve*t*t).upper() for t,y in q)
        aj=al*s*s
        h=min(((curve/3-aj)*M**3).lower(),
              (2*(curve*W*W-aj*M*M)*(M-W)).lower())
        if not h>0:continue
        t=W.max(M-(h/(la*s*s)).sqrt())+num('.000001')
        assert W<t<M and la*s*s*(M-t)**2<h and M<3*t
        x=t*s
        y=(x+(x*x+8).sqrt())/2
        alpha=(8*phi(y)*(y-x)**2).sqrt()+2*(phi(x)-x*Phi(-x)).sqrt()
        V=k*k/(ratio*m*m)
        d0=(2*mu*V/n).sqrt()
        cd=la*alpha*d0/(2*s).sqrt()
        c1=la*V*(Phi(-x)+alpha/(d0*(2*s).sqrt()))
        A=1+(c1+eta*(n*n-n))/(n*n)
        C0=la*x*m
        Tot=X+cd+(1+eta)*(c3+num('6.17')/n**2)+eta*n*(num('3.22')-c3)+(A-1)*2*n*mu
        b=1-eta
        G=sq*p*((R(10).sqrt()/p).log()/num('.45')).sqrt()
        coeff=(A-C0/(n*mu**2)-Tot/(2*n*mu))
        out.append(dict(k=R(k),M=M,W=W,U=U,R2=R2,ratio=ratio,tau=tau,al=al,bt=bt,curve=curve,x=x,eps=eps,p=p,B=G,cl=X,c3=c3,cd=cd,A=A,b=b,C0=C0,L=Tot,a1=coeff,F=coeff/Tot,mu=mu,nu=nu))
    return max(out,key=lambda x:x['F'].lower())
def profile(k):
    assert k in (16,17)
    return rad(k,num('5.62'),num('4.12'),num('6.13'),num(2*k+39))
if __name__=='__main__':
    import sys
    q=profile(int(sys.argv[1]))
    print({i:float(z)for i,z in q.items()},flush=True)
