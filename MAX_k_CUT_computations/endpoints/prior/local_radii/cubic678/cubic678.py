"""Directed bounds for the weighted four-moment line estimate."""
import sys
sys.path.insert(0,'.')
if not __debug__:raise RuntimeError('assertions required')
import tails as tail
from grams import *
import json
ctx.prec=160
def direct(f,L,U):
 v=C.integral(lambda x,an:f(x),L,U,rel_tol=a('1e-22'),abs_tol=a('1e-22')).real
 assert v.is_finite() and v.rad()<a('1e-18')
 return v
def cholesky(mat):
 for i in range(len(mat)):
    for j in range(i+1):
        u=mat[i,j]-sum((mat[i,k]*mat[j,k] for k in range(j)),R(0))
        if i==j:
            assert u>0,(i,u)
            mat[i,j]=u.sqrt()
        else:mat[i,j]=u/mat[j,j]
def coeffs():
 q=json.load(open('line.json'))
 f=a
 dep=f(q['shift'])
 assert q['line']==['1','.167','.019'] and q['cmax']=='4.35'
 Q=np.array([[[sum(f(q['Q'][j][x][y])*comb(j,i)*(-dep)**(j-i)for j in range(i,5)) for y in range(4)]for x in range(4)]for i in range(5)])
 for i in range(5):
  assert (Q[i].astype(float)==Q[i].T.astype(float)).all()
  C0=sum(Q[j]*comb(j,i)*a(4.35)**(j-i) for j in range(i,5))
  cholesky(C0)
 return Q
def gram(k,z,theta,Q,fac):
 G=Gram(k-1,True,6)
 Q2=np.full((7,4,4),R(0),dtype=object)
 for j,s in enumerate([R(1),-z,z*z/2]):Q2[j:j+5]+=Q*(s/fac)
 mats=G.matrices(G.radial(0,1,0,theta=theta),gamma=ga)
 top=0
 for ix,m,d in mats:
     A=np.sum(Q2[:,ix[:,None],ix[None,:]].transpose(1,2,0)*m,axis=-1)
     vm=np.linalg.eigvalsh(np.array(A,dtype=float))[-1]
     lim=a(math.ceil(vm*10000+0.1))/10000
     cholesky(np.eye(len(A),dtype=int)*lim-A)
     if lim>top:top=lim
 return top
def price(k,Q):
 n=k-1;m=k-2;alpha,gamma=tail.moments(k)
 s=(a(k)/n).sqrt();theta=a(1)/(k*m);sig=(1-a(1)/(n*n)).sqrt()
 la=gamma*(n-1)/(2*n*s);b=gamma*s/2;K=alpha*s/sig
 T=a('4.35');F=a('.4')
 fac=a({6:'1.034',7:'1.038',8:'1.039'}[k])
 # log(W/P) convexity not used, verify directly
 assert la>0 and la<a('.1') and b<a('.167')
 assert 1+a('.167')*T+a('.019')*T*T>(a('.167')*T).exp()
 for i in range(-60000,47500):
    u=a(i)/10000
    # assess via lower bound for log-ratio slope by evaluation on each box
    v=u.union(u+a(1)/10000)
    if not (-theta*v*v/2-la*v).exp()>fac*a('.737')*(a('1.305')-a('.0993')*v-v*v/30):
        raise AssertionError((i,u,la))
 J=lambda m:(1-theta)**(-a(m+6)/2)*(1+theta*a(6*m).sqrt()/2)**2
 D=lambda x:1+x*x+(x*x-1)**2/2+(x**3-3*x)**2/6
 fn=lambda x:D(x)*tail.phi(x)*(theta*x*x/2+la*x).exp()
 eps=a('1e-35')
 A=(b*T).exp()*(direct(lambda x:fn(x)/(x-T),a('4.75'),18)+direct(lambda x:fn(x)/(-x),-18,-6)+eps)
 B=direct(lambda x:fn(x)/(T-x),-18,T-F)+direct(fn,T-F,18)/F+eps
 M=4*tail.phi(T-F)*(D(T+F)*D(T-F)).sqrt()*(theta*(T+F)**2/2+la*(T+F)).exp()
 h=(a(m)/k).sqrt()
 C0=n*J(m-1)*(direct(lambda x:D(x)*tail.phi(x)*(theta*x*x/2+b*h*x).exp(),T/h,18)+eps)
 top=gram(k,a('.167')-b,theta,Q,fac)
 high=(top+max(1,ga)*(A*J(m)+(B+M)*C0))/(n*n*K)
 print(k,*(round(float(x),9) for x in [top,A*J(m),C0,B+M,high]),flush=True)
 return high
if __name__=='__main__':
 q=coeffs()
 for k,v,e in [(7,'.86','.030'),(8,'.88','.026'),(6,'.84','.033')]:
    ga=a({6:1,7:1,8:1.20}[k])
    h=price(k,q)
    t,u=tail.remainder(k,a(v),a(e))
    z=t+u*a({6:'.235238',7:'.184922',8:'.155648'}[k])
    res=u*ga/(k-1)**2+1/((k-1)*a(v))**4
    print(k,ga,'high',z,'first cost',1-res,flush=True)
    assert h<a({6:'.235238',7:'.184922',8:'.155648'}[k])
    assert z<a({6:'.2871',7:'.2117',8:'.1705'}[k])
    assert 1-res<a({6:'.95906',7:'.97186',8:'.97547'}[k])
