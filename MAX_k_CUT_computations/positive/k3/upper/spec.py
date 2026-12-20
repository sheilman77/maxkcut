from base import *
from math import factorial
S=[['0','.905','1'],['.0125','1.437233','-.146713'],['.035','.296833','-.230959'],['.1','1.457754','-.619603'],['.26','1.948673','-1.470905'],['.65','.563039','-1.783089'],['1.6','-.481106','-1.407525'],['4','-.683784','-.283642'],['10','-.188673','.291740']]
S=[tuple(map(A,s))for s in S]
def P(y):return sum((a+b*y)*(-c*y*y).exp()for c,a,b in S)
def dP(y):return sum((b-2*c*y*(a+b*y))*(-c*y*y).exp()for c,a,b in S)
boost=A('.8')
rate=A('.16')
Snew=S+[(c+rate,a*boost,b*boost)for c,a,b in S]
N=168
w=[A(1)/(2**j*factorial(j)) for j in range(N+1)]
def base(N):
 a,b=cd(N)
 return [bb-aa+(A(comb(j,j//2))/2**j if j%2==0 else A(0))for j,(aa,bb) in enumerate(zip(a,b))]
def verify_P():
 d=base(240)
 R=[A(1),(pi/2).sqrt()]
 for j in range(2,241):R.append(j*R[-2])
 c=[d[j]*R[j]/factorial(j)for j in range(1,241)]
 q=[(i+1)*v for i,v in enumerate(c[1:])]
 def ok(a,b):
    m=(a+b)/2
    t=A(m);y=A(m,(b-a)/2)
    L=cpoly(y,q)/cpoly(y,c)+dP(y)/P(y)-y
    val=(cpoly(t,c)*P(t)*(-t*t/2).exp()).log()+(y-t)*L
    if L.is_finite() and val>0 and P(y)<y+6:return 1
    assert b-a>2**-20,(m,val)
    return ok(a,m)+ok(m,b)
 print('P',sum(ok(i/32,(i+1)/32) for i in range(304)))
 # Check P(y)-y. Cancel the unit linear term symbolically, since
 # repeated interval occurrences of y lose more than the slack here.
 assert S[0][0]==0 and S[0][2]==1
 L0=A('.7692')
 for j in range(304*4,14*128):
    y=A(2*j+1,1)/256
    excess=S[0][1]+sum((a+b*y)*(-c*y*y).exp()for c,a,b in S[1:])
    assert excess<6 and excess-L0/(1-L0/y)>A('.00049'),(y,excess)
 loss=A(0)
 for c,a,b in S[1:]:
    assert (a+14*b)*b>0
    assert 28*c*abs(a+14*b)>abs(b)
    loss+=abs(a+14*b)*(-c*196).exp()
 assert loss<A('.07') and S[0][1]-loss>L0/(1-L0/14) and S[0][1]+loss<6
def moments_derivative(r,level,n):
 n*=2
 y=[A(0)]*(n+1)
 dy=[A(0)]*(n+1)
 for c,a,b in Snew:
    T=1/r+(2*c+level)*r
    T1=-1/r**2+(2*c+level)
    V=moments(n+1,T)
    B=b*r.sqrt()
    g=a/(r*r.sqrt())
    h=B/(r*r.sqrt())
    A1=-3/(2*r)
    A2=-1/r
    for j in range(n+1):
        U=g*V[j]
        V1=h*V[j+1]
        y[j]+=U+V1
        dy[j]+=U*(A1-(j+1)*T1/(2*T))+V1*(A2-(j+2)*T1/(2*T))
 return y[::2],dy[::2]

def gram(r,der):
 R,R1=moments_derivative(r,1,2*N)
 S1,S2=moments_derivative(r,0,N)
 Y,Y1=moments_derivative(r,-1,0)
 U=Y[0]
 U1=Y1[0]
 C=[s/U for s in S1]
 D=[(s-t*U1)/U for s,t in zip(S2,C)]
 if der:
    G=[[w[i]*w[j]*(R1[i+j]-S2[i]*C[j]-S1[i]*D[j]) for i in range(j+1)]for j in range(N+1)]
 else:
    G=[[w[i]*w[j]*(R[i+j]-S1[i]*C[j]) for i in range(j+1)]for j in range(N+1)]
 return arb_mat([G[j]+[G[i][j] for i in range(j+1,N+1)]for j in range(N+1)]),C,U,D,U1

def l2(G):return sum(abs(t).upper()**2 for t in G.entries()).sqrt()
def start(l,r,prt=False):
 m=(l+r)/2
 x=m.union(l).union(r)
 G,C,U,*_=gram(m,False)
 G1,_,_,D,U1=gram(x,True)
 nu=l2(G1).upper()*(r-l)/2
 V=arb_mat(N+1,1)
 V[0,0]=1
 for i in range(16):
    V=G*V
 V=arb_mat([[a.mid()]for a in V.entries()])
 V=V/sum(t*t for t in V.entries()).sqrt()
 M=V*V.transpose()
 lam=(V.transpose()*G*V)[0,0]
 residual=l2(G*V-V*lam).upper()
 Q=G-M*lam
 Q=Q*Q
 Q=Q*Q
 tau=l2(Q).sqrt().sqrt().upper()+nu+residual
 err=(tail(x,2*N+1)*A(6)/5/A(2*N+2).sqrt()).upper()
 LL=lam.upper()+nu+residual
 beta=1-tau/LL
 delta=1-tau-err
 shift=A('.69')*(lam/U).sqrt()
 vw=[a*b for a,b in zip(V.entries(),w)]
 h=sum(a*b for a,b in zip(vw,C))-shift
 assert beta>0 and beta<1 and delta>0 and delta<1 and LL>tau and tau>0
 return x,vw,h,delta,tau,delta**2/beta

def outside(l,r,vw,h,z0,z1):
 q=1/r+r
 A0=l.sqrt()
 def incomplete(n,t):
    a=z1
    ex=(-t*a*a/2).exp()
    y=[(pi/(2*t)).sqrt()*(a*(t/2).sqrt()).erfc(),ex/t]
    for k in range(2,n+2):
       y.append(((k-1)*y[-2]+a**(k-1)*ex)/t)
    return [(A(6)*y[j]+r.sqrt()*y[j+1])/(l*A0)for j in range(n+1)]
 R=incomplete(4*N,q)[::2]
 S1=incomplete(2*N,1/r)[::2]
 U=incomplete(0,1/r-r)[0]
 a=[abs(t)for t in vw]
 big=sum(p*b*R[i+j]for i,p in enumerate(a)for j,b in enumerate(a))+2*abs(h)*sum(t*u for t,u in zip(S1,a))+h*h*U
 small=(cpoly(z0*z0,a)+abs(h)*(r*z0*z0/2).exp())**2*z0*(A(6)+r.sqrt()*z0)/(l*A0)
 return (small+big).upper()
