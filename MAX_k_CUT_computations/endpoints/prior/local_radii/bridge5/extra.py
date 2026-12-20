from verify import *
def checksmall():
 ctx.prec=96
 # First moment support of a single cell.
 for j in range(-30000,0):
    lo=A(j)/10000
    assert phi(lo+A(1)/10000)**2<a('.407')*Phi(lo)
 assert phi(A(3))*A(10)/3<a('.407')
 assert 1/pi<a('.407')
 # Three linear lower bounds for the noise transfer cost.
 for slope,err in budget:
    x=A(slope.numerator)/slope.denominator*a('.290742')*rt
    tot=A(0)
    for ww,row in zip(W,G):
      z=A(0)
      for b,g in zip(R,row):
        y=A(g)
        d=(0 if x<y else x-y)
        e=(-45*(1-x/y)).exp() if x<y else A(1)
        z+=A(b)*(d+y*e/45)
      tot+=A(ww)*z
    tot*=20*p0
    print('support',slope,tot,flush=True)
    assert tot+a('.000001')<A(err.numerator)/err.denominator
 # Exterior error in all six comparisons.
 # half-normal u>=0, normal w of variance .3, radius b~chi2.
 def series(j,c,q):
    # E[(chi_j)^q 1{chi_j>=c}]
    return 2**(A(q)/2)*(c*c/2).gamma_upper(A(j+q)/2)/(A(j)/2).gamma()
 v=a('.3').sqrt()
 def tail(u,w,b):
    def mom(i,j,k):return series(1,A(u),i)*v**j*series(1,A(w)/v,j)*series(2,A(b),k)/2
    C=mom(0,0,0);U=mom(1,0,0);B=mom(0,0,1);W=mom(0,1,0)
    V=a('1.5')*B+a('.54')*mom(0,1,1)+a('.13')*mom(0,0,2)+a('1.83')*(a('1.35')*W+a('.7')*C)
    Z=rt*(a('1.72')*U+a('.25')*mom(1,1,0)+a('.10')*mom(1,0,1))
    return 40*(a('.16')*(V+Z)+a('.18')*rt*U+a('.1')*C)
 q=tail(6,0,0)+tail(0,3.3,0)+tail(0,0,7)+tail(5.89,2.5,0)
 print('Exterior',q)
 assert q<a('.000001')
if __name__=='__main__':checksmall()
