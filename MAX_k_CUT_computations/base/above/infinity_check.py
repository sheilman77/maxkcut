"""Arithmetic audit for the unbounded k >= 10^6 argument.
All inequalities are checked at their monotone endpoints."""
from flint import arb as R,ctx
ctx.prec=160
if not __debug__: raise RuntimeError("Enable assertions")

k=R(1000000)
n=k-1
L=k.log()
r=k/(k-2)
sq2=R(2).sqrt()
def phi(t):
    return (-t*t/2).exp()/(sq2*R.pi().sqrt())

# Lower maximum bound and normalized mass entry.
t=R('1.2')*L.sqrt()
assert k*t*phi(t)/(1+t*t)>4
assert R('1.2')*(1-R(-4).exp())-R(2)**(-999999)*phi(R(0))/L.sqrt()>R('1.17')
mu=R('1.17')*L.sqrt()
assert mu>R('4.34')
assert k/(n-1)*2<R('2.01')
z=R('.07')
entry=R('2.01')*L*L+1
assert k/n*2*L*(2+z)*z/k.sqrt()+k*k/n**3*entry < z*z
assert entry/(n*mu**2)<R('.0003')
assert n*2*L*(2+z)*z/(k*k.sqrt()*mu**2)<R('.0003')
assert R('.0003')+R('.2')*k**(-4)<R('.001')
assert z+R('.16')*k**R('-4.8')<R('.071')
assert R('1.071')*sq2/R('1.17')<R('1.30')

# Width and price estimates.
z=R('.071')
U=R('1.14')
B=R('1.2')*z/mu
assert (sq2*r*R('1.2')*z+B*B/2).exp()<U
assert 4*r*r*U**4<7 and U**6/2<R('1.2')
assert 2*R('1.30')**2/R('.999')-1 < R('2.4')
assert 1/(U*(1+R('3.4').sqrt())**2)>R('.108')
assert (R('.108')-R('.008'))*n/k>R('.0999')
assert R('31.25')*(14*L/k+R('1.2')*z**2/mu**2)<R('.02')

# Cubic term.
def density(x):
    y=x*x
    return (R('1.5')*(1+y)-y*y/2+y**3/6)*phi(x)
t=R('4.15')
assert (-n*t*phi(t)/(1+t*t)).exp()<R('7e-8')
assert R('1.61')*125*R('7e-8')**(R(2)/3)<R('.0035')
assert density(R('3.9'))<R('.099') and density(t)<R('.054')
assert R('.054')*(1+R('.25')/t)**4<R('.099')
assert 4*(R('2.071')/k)**R('.75')*343<R('.076')
assert 2*(R('.0035')+R('.198')+R('.076'))<R('.556')

# Energy comparison.
eta=R('.0001')
assert R('.556')+R('.0042')+R('6.44')*eta+R('6.17')/n**2*(1+2*eta/n**2) < R('.57')
assert (1-2*eta/n**2)*(n/k)**2>R('.99')
assert R('3.8')>R('3.7')*(k/n).sqrt()
assert 2*n/(n-1)<R('2.01')
assert 4*R('3.22')*R('2.01')*L*(k/mu)**2*k**R('-7.22')<R('.001')
assert R('2.01')*(2*k/n).sqrt()*R('3.8')<11
assert R('.30')*R('1.001').sqrt()<R('.301')
assert 1-R('.60')*eta/(2*n**3)>R('.99')
assert R('.60')*R('.74')<1
assert 11*L**2/(n*mu**2)<R('.00012')
assert R('1.001')**2 < R('1.003')
assert R('.00012')+R('.3')/(n*mu)+R('.001002')*(R('.25')+R('.00012')*R('1.001')**4)<R('.01')
assert R('.99')*R('.0999')-R('.301')/mu>R('.028')
assert R('.99')*R('.0999')/2-R('1.003')*R('.00012')>R('.04')
assert R('.99')-R('1.01')*R('.02')>R('.96')
assert R('.028')*mu**2/2>k**R('-3.5')
print("Checked all arithmetic estimates at the k=1000000 boundary.")
