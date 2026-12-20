"""Auxiliary scalar constants in the uniform estimates for k >= 1001."""
from verify_broad import *
assert Q(A('3.09'))>1/A(1001)>Q(A('3.091'))
def slopes():
    # Coefficients use b^j/k^a decreasing for b >=3.09, j <= 9a
    ml=A('3.09');mh=A('3.091');k=1001
    assert all(mh**j/k<A(t) for j,t in [(2,'.01'),(3,'.03'),(4,'.093'),(5,'.29'),(6,'.90')])
    b=ml
    V=A('1.011');J=A('.511');K=A('1.035');U=A('1.05');lam=A('1.14')
    assert 1/(1-A('.01'))<V and 1/(2*(1-2*A('.01002')))<J and 1/(1-3*U*U*A('.01002'))<K
    assert 2*(1-1/b**2)>2*J*(1+1/b**2)+6*U*A('.47')*A('.01')
    assert (1+1/b**2+2/b**4)/(1-1/A(1000)**2)<lam
    assert (1+3/b**2+6/b**4+6/b**6)/3<A('.47')
    # L divided by b^4 excluding positive-part maximum of linear minus quintic
    u=U*b
    d=A('.47')
    s0=A('.8')+2*V*(b+A('.4')+A('.4')*(b+1)**2)
    s1=J*(2*b*(1+b*b)+A('.4')*(b+1)**4)
    s2=d*A('.03')*(3+3*u*u)+2*K*A('.01')*(A('1.12')*u**3+1)*U*U
    s3=2*lam*b*b*u
    s4=3*A('.03')+2*V/(k*b)+A('1.5')*b**4*A('.03')/1000
    out=sum([s0,s1,s2,s3,s4])/b**4
    print('L coefficient',upper(out))
    assert out<A('2.1')
    assert 8*lam/5*(2*lam/5).sqrt().sqrt()<A('1.6')
    assert 1/(1-A('.001'))**2*(A('.0315')+A('.8')*A('.03').sqrt()/A(k).sqrt().sqrt())<A('.058')
    assert A('3.75')*K*(1/b**2+U**2)**2<6
    assert 10*K/6*(3*U/b**2+U**3)**2<4
    assert A('1.5')*lam*A('.01')*A("1.002")<A('.018')
    assert A('.5')+A('.5')/1000+A('.5')/1000**2+2*lam/A('2.25')*(-5*b*b/8).exp()<A('.505')
    assert A('.95')*(A('.65')*b)**3-3*A('.65')*b>1
    assert ((A('.65')*b)**2+2)*(b+1/b)*(-A('.345')*b*b).exp()<1
    print('slopes passed')
if __name__=='__main__':slopes()
def stages():
    # Eeff <= .506; a >= .98 n mu^2; c <= .018 n mu^2; a theta^2/b <= .013
    m=A('3.09')
    assert A('1.002')*A('.506')/((A('.98')*A('.20')-A('.018')-A('.013'))*m*m)<A('.36')
    assert A('1.002')*A('.506')/((A('.98')*A('.48')-A('.018')-A('.013'))*m*m)<A('.35')**2
    assert A('.506')/(1000*(A('.997')-A('.013')/(A('.98')*A('.48')-A('.018'))))<A('.025')**2
    # exact stage
    for beta in (A('.48'),A('.8')):
        g=A('.94')*beta-A('.06')-A('.013')
        assert A('.127')/g<A('.35')
    v=A('.127')/g
    z=(A('.127')/(A('.997')-A('.013')/(A('.94')*A('.8')-A('.06')))).sqrt()
    xi=(A('.127')+A('.06')*v)/A('.94')
    print('high v,z,xi',*[upper(z0) for z0 in (v,z,xi)])
    assert v<A('.19') and z<A('.365') and xi<A('.15')
if __name__=='__main__':stages()
