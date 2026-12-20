from coeff import *
def tang2(k,M,U,R2,m=4):
    n=k-1
    mu,nu,_=common(k)
    a=1/R(n*n-1).sqrt();r=1/R(n)
    b=a*U
    def h(z):
        return a*a*sum((2*m-2*i+1)*L(z-i*b/m)for i in range(1,m+1))/(2*m*m)
    def H(z):
        return Phi(z)**k*(-R2*h(z)).exp()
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
    alpha=2*n**3*a*integ(lambda z:H(z)*h(z)*L(z))
    beta=2*n**3*a*a*R2*num('.31')*integ(lambda z:H(z)*h(z))
    assert alpha>0 and beta>0
    pts=[val(num(i)/20)for i in (-100,-50,-26,-16,-10,-6,-3,0,4,8,13,20,30,50,80,120)]
    def intersect(A,B):
        u,v=A;x,y=B
        assert v>y
        return (x-u)/(v-y)
    z=[intersect(a,b)for a,b in zip(pts,pts[1:])]
    assert all(a<b for a,b in zip(z,z[1:]))
    # The extreme supporting lines apply on the two outer rays.
    def score(t):
        return min((a+b*t).upper()for a,b in pts)+beta*t.max(R(0))
    q=[(t,score(t))for t in [-U,*z,M]]
    return alpha,beta,q

from rare2 import rare
def centered(k,R2,alpha,eta,new=True,debug=False):
    n=k-1
    s=(R(k)/n).sqrt()
    r1=min(rare(n,num('.75'),num(i)/10).upper()for i in range(-5,60))
    r2=min(R(1),min(rare(n,num('1.1'),num(i)/10).upper()for i in range(-5,60)))
    N=n-1
    w=1-eta*(n-1)
    d=alpha*s/(2*w)
    def test(l):
        h=l+d*(R2-N-6)
        bnd=1/h+(d*num('.12')*R(2*N+4).sqrt()+d*d*(6*N+56)*num('2.1')/l)/(h*h)
        if new:return num('.975')*bnd+(num('.23')*r2+num('1.3425')*r1)/l<1
        return num('1.07')*bnd+num('1.3425')*r1/l<1
    lo=R(0);hi=R(3)
    for _ in range(28):
        t=(lo+hi)/2
        if test(t):hi=t
        else:lo=t
    assert w>0 and hi>0 and test(hi) and R2>N+6 and r1>0 and r2>0
    if debug:print(float(d),float(r1),float(r2))
    return 2*hi/s
def rad(k,M,W,U,R2,ratio=num('.7'),tau=num('1.6'),debug=False):
    n=k-1
    mu,nu,ranks=common(k)
    s=(R(k)/n).sqrt()
    m=mu*s
    la=n*(nu-1)/(n-1)
    al,bt,q=tang2(k,M,U,R2)
    eps,p=bad(k,M,W,U,R2)
    eta=eps/tau
    assert eta*n<1 and 2-tau-eps>0
    c3=min(centered(k,R2,al,eta,new).upper() for new in (True,False))
    out=[]
    for aa in range(75,201):
        curve=num(aa)/1000
        if not curve>5*al*s*s:continue
        X=max((y+curve*t*t).upper() for t,y in q)
        aj=al*s*s
        h=min(((curve/3-aj-2*aj/3*(aj/curve).sqrt())*M**3).lower(),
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
    M={10:490,15:515,20:535,25:555,30:570,35:580,40:590,45:600,50:610}
    lo=k-k%5
    M=num(M[lo]*(5-k%5)+M.get(lo+5,0)*(k%5))/500
    return rad(k,M,(M+num('.35'))/sq,num(7),num(2*k+36))
