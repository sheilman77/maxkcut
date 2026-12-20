from proof import *
r=A(1)/n
def lattice(sign):
 N=9;radius=12;degree=140
 rho=t*sign;h=A(1)/N;var=1-rho**2
 q=(-2*pi**2*N**2*(1-t)/k).exp()
 alias=4*q/(1-q)**2
 s=1+t
 outside=2*s/radius*(-radius**2/(2*s)).exp()
 inside=h+(2*pi*s).sqrt()
 pre=k/(2*pi*var.sqrt())
 loss=alias+2*pre*outside*inside
 tail=A(0,(t**(degree+1)/4).upper())
 weights=[];term=A(1)
 for j in range(1,degree+1):
    term*=rho/j
    weights.append(term)
 rows=[]
 for i in range(-radius*N,radius*N+1):
    x=i*h
    col=[];c,b=A(0),phi(x)
    for j in range(degree):
        col.append(b)
        c,b=b,x*b-j*c
    rows.append((i,Phi(x),col,[q*w for q,w in zip(col,weights)]))
 total=A(0)
 for i1,(i,c,col,_) in enumerate(rows):
    for j,d,_,weighted in rows[:i1+1]:
        cdf=c*d+sum(j1*j2 for j1,j2 in zip(col,weighted))+tail
        exponent=-(i*i+j*j-2*i*j*rho)/(2*N**2*var)
        total+=(1 if i==j else 2)*exponent.exp()*cdf**n
 ans=pre*h*h*total+A(0,loss.upper())
 assert ans.is_finite()
 return ans
def constants():
 ctx.prec=192
 z=(A(2)/k-1).erfinv()*rt
 h=((1-t)/(1+t)).sqrt()
 H=acb.integral(lambda x,_: (-(z*z)/(1+x.sin())).exp(),-t.asin(),t.asin()).real*k/(4*pi)
 hp=Phi(h*z)-Phi(z/h)
 J=(lattice(1)-lattice(-1))/2
 assert (H-J)*r*r/t**3<A(epsB.numerator)/epsB.denominator
 assert hp>H>0 and r*r/t**3*k*(hp-H)<a('.05')
 assert abs(rt*ht-a('2.6201618703718204'))<a('1e-15')
 print("Borell",H,J,(H-J)*r*r/t**3,flush=True)
def checksmall():
 ctx.prec=96
 for j in range(-30000,0):
    lo=A(j)/10000
    assert phi(lo+A(1)/10000)**2<a('.407')*Phi(lo)
 assert phi(A(3))*A(10)/3<a('.407') and 1/pi<a('.407')
 alpha=acb.integral(lambda x,an:k*x*phi(x)*Phi(x)**n,-12,12).real/n + A(0,a('1e-28'))
 U=up(alpha,46)
 L=-up(-alpha,46)
 vals=[Q(L),Q(U)]
 def series(j,c,q):
    return 2**(A(q)/2)*(c*c/2).gamma_upper(A(j+q)/2)/(A(j)/2).gamma()
 v=(A(m)/(2*k)).sqrt()
 for j in [50,55,60,65,70]:
    slope=Q(j,100);x=rt*(A(j)*U/100);d0=3*k*m
    tot=A(0)
    for ww,row in zip(W,G):
      z=A(0)
      for wr,g in zip(R,row):
        y=A(g)
        d1=0 if x<y else x-y
        e=(-d0*(1-x/y)).exp() if x<y else A(1)
        z+=A(wr)*(d1+y*e/d0)
      tot+=A(ww)*z
    tot*=2*ne*p0
    tot+=2*ne*p0*x*(series(m-1,A(8),0)+Phi(-A(5)/v)+Phi(-A(3)/v)*(-A(9)*k*k/(m*m)).exp())
    vals.extend([slope,Q(up(tot,45))])
    print('support',k,slope,tot,flush=True)
 Path(f'support{k}.txt').write_text(' '.join(map(str,vals))+'\n')
 def tail(u,w,b):
    def mom(i,j,p):return series(1,A(u),i)*v**j*series(m-1,A(b),p)*series(1,A(w)/v,j)/2
    C=mom(0,0,0);U=mom(1,0,0);B=mom(0,0,1);W=mom(0,1,0)
    V=a('1.8')*B+a('.50')*mom(0,1,1)+a('.15')*mom(0,0,2)+a('1.74')*(a('1.8')*W+a('1.4')*C)
    Z=rt*(a('2.4')*U+a('.29')*mom(1,1,0)+a('.18')*mom(1,0,1))
    return 4*ne*(a('.20')*(V+Z)+a('.35')*rt*U+a('.06')*C)
 ext=tail(6,0,0)+tail(0,a('3.8'),0)+tail(0,0,a('7.6'))+tail(a('5.45'),3,0)
 print('Exterior',ext)
 assert ext<a('.0000025')
if __name__=='__main__':
 checksmall()
 constants()
