from htab import *
def far():
 P=30; J=100
 sr=[a(i).sqrt() for i in range(P+1)]
 C=a(0)
 for j in range(-12*J,12*J):
   y=(a(j)+a(1)/2)/J; ym=(a(abs(2*j+1)-1))/(2*J);yp=ym+1/a(J)
   H=[a(1),y]; mag=[a(1)]
   for p in range(1,P):
      H.append((y*H[p]-sr[p]*H[p-1])/sr[p+1])
      mag.append(abs(H[p])+sr[p]*mag[-1]/(2*J))
   K=sum(mag[p]**2/w(p) for p in range(P))+a(1024)/2**P*(yp*yp/3).exp()/(a(3)/4).sqrt()
   C+=K*(-a(7)/15*ym*ym+a('.1')*yp).exp()/max(a('.1'),8-y-1/(a(2)*J))
 C/=J*(2*arb.pi()).sqrt()
 print('far',C)
 assert C<a('1.25')
 assert (C+a('.003'))*(8*a('.166')).exp()<a('4.95')
def radial():
 import builtins
 def max(values):return builtins.max(x.upper() for x in values)
 ctx.prec=160
 A=a('2.4');B=a('1.70');C=a('1.045');D=a('4.95')
 z0=(A-B)/C;z1=(D-B)/C
 scale=a(6)/5; lam=a(14)/15; lam2=lam-a('.011')*scale
 # E_{Gamma(k)} multiplier integrals
 q0=z0**2/scale;q1=z1**2/scale;q2=64/scale
 def mom(j):
    k=a(3)/2+j; v=k+a('.5')
    P0=(lam*q0).gamma_upper(k)
    P1=(lam*q1).gamma_upper(k)
    P2=(lam*q2).gamma_upper(k)
    return ((k.gamma()-P0)*A+(P0-P1)*B+(P1-P2)*D)/lam**k+((lam*q0).gamma_upper(v)-(lam*q1).gamma_upper(v))*C*scale.sqrt()/lam**v+(lam2*q2).gamma_upper(k)*D*(-a('.011')*64).exp()/lam2**k
 M=[mom(j) for j in range(30)]
 r=a(1)/4; u=a('.68')
 fac=D/(1-u*u)**a('1.5')/(lam2-2*u/(1+u))**a('1.5')
 L=9
 def Lag(l,m):
   k=a(l)+a('1.5')
   return [(-1)**j*((k+m).gamma()*factorial(m)).sqrt()/((k+j).gamma()*factorial(m-j)*factorial(j)) for j in range(m+1)]
 def schur(l,m):
   def inner(U,V):
      return sum(x*y*M[l+i+j] for i,x in enumerate(U) for j,y in enumerate(V))
   mat=[Lag(l,m+j) for j in range(L)]
   return sum(r**(2*i+2*j)*inner(U,V)**2 for i,U in enumerate(mat) for j,V in enumerate(mat)).sqrt()
 def pure(d):
   return max(sum(x*y*M[l+i+j] for i,x in enumerate(Lag(l,m)) for j,y in enumerate(Lag(l,m))) for l in range(d+1) for m in range((d-l)//2+1))
 Q=[pure(d) for d in range(22)]
 K=a('.29074')*(a(5)/4).sqrt()/(1-r*r).sqrt()
 for p in range(6):
   d=5-p
   tail=fac*(r/u)**(2*L)/((1-(r/u)**2)*u**d)
   skip=sum(Q[d+2*j]*r**(2*j) for j in range(1,L))
   upper=max([skip]+[schur(l,m) for l in range(d+1) for m in range((d-l)//2+1)])+tail
   print(p,tail,skip,upper*w(p),upper*w(p)*r**4/K)
   assert upper*w(p)*r**4/K<a('.084')
if __name__=='__main__':far();radial()

def moment_check():
 from flint import acb
 ctx.prec=160
 def integral(j):
    def f(x,analytic):
        return 5*x**j*(-x*x/2).exp()/(2*a.pi()).sqrt()*((-x/a(2).sqrt()).erfc()/2)**4
    return acb.integral(f,-16,16,rel_tol=a('1e-20'),abs_tol=a('1e-20')).real+a(0,'1e-40')
 mu,nu=integral(1),integral(2)
 g=5*(nu-1)/(a(15).sqrt()*3*mu)
 s=(a(5)/4).sqrt()
 assert mu/4>a('.29074')
 assert a('.09928')<3*g/(8*s)<a('.09930')
 assert g*s/2<a('.166')
 print('moments',mu,nu)
if __name__=='__main__':moment_check()
