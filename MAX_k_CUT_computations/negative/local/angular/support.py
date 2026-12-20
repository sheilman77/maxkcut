from proof import *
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
 for j in [38]:
    slope=Q(j,100);x=rt*(A(j)*U/100);d0=3*k*m
    tot=A(0)
    for ww,row in zip(W,G):
      z=A(0)
      for wr,g in zip(R,row):
        y=A(g)
        assert x<y or x>=y, "Increase precision to resolve the support comparison"
        d1=0 if x<y else x-y
        e=(-d0*(1-x/y)).exp() if x<y else A(1)
        z+=A(wr)*(d1+y*e/d0)
      tot+=A(ww)*z
    tot*=2*ne*p0
    tot+=2*ne*p0*x*(series(m-1,A(8),0)+Phi(-A(5)/v)+Phi(-A(3)/v)*(-A(9)*k*k/(m*m)).exp())
    vals.extend([slope,Q(up(tot,45))])
    print('support',k,slope,tot,flush=True)
 Path(f'{sa}support{k}.txt').write_text(' '.join(map(str,vals))+'\n')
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
