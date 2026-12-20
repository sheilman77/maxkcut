"""Directed proof on all integer k from 1001 through four million."""
from verify_broad import *
def compute(l,h,mesh=100):
    M=mu(l)
    k=box(l,h);n=k-1;ysc=(A(l)/(l-2)).sqrt()
    b=box((A(2)/l).erfcinv()*A(2).sqrt(),(A(2)/h).erfcinv()*A(2).sqrt())
    s=t=b;u=b+A('.15')
    V=1/(1-b*b/k);J=1/(2*(1-2*b*b/n));K=1/(1-3*u*u/n)
    v1=v2=v3=A('1e-20')
    for j in range(16*mesh):
        y=box(A(j)/mesh,A(j+1)/mesh)
        w=h*phi(A(j)/mesh)*Q(-ysc*A(j+1)/mesh)**(l-1)/mesh
        # Positive and negative parts of g1 handled separately.
        a=(y-b).max(0)
        c=(b-y).max(0)
        g1=2*a*(phi(y)-b*Q(y)).max(0)+c*c*c*phi(y)
        g2=(y-s)*(y-s)*((1+s*s)*Q(y)+(y-2*s)*phi(y))
        r=(y-u);r=r*r*r
        v1+=w*g1;v2+=w*g2;v3+=w*r*r
    E=1+A("1e-9")+k*V*v1+k*J*v2+K*A('1.12')/3*v3
    eta=b**4+16
    assert b>A('3.09') and b<A('5.1') and M>b
    T=(eta**2/(552*l)+4*(b*b+3)**2/l**2+14*A("1.01")*eta*(-5*b*b/8).exp()/(12*l))*(1+1/A(l-1))
    T+=1/A(l)
    ratio=(E+T)/(M*M)
    assert ratio<A(".126") and v3<1
    return M,b,ratio,v3
def main():
    records={}
    for row in open("broad.log"):
        lo,hi,near,x0,a0,a1,i,j,beta=row.split()
        if int(lo)<1001:continue
        assert near=='0'
        records.setdefault((int(lo),int(hi),x0,a0,a1),[]).append((int(i),int(j),A(beta)))
    l0=1001
    for (l,h,x0,a0,a1),rows in sorted(records.items()):
        assert l==l0 and l<=h<=4000000
        l0=h+1
        prev=0
        for i,j,beta in rows:
            assert i==prev and j>i and beta>A('.20')
            if i>=40 and j<=200: assert beta>A('.48')
            if i>=80 and j<=120: assert beta>A('.80')
            prev=j
        assert prev==600
        M,b,ratio,v3=compute(l,h)
        x0,a0,a1=map(A,(x0,a0,a1))
        assert 0<x0<A('3.2') and M>3 and 0<a0*A('1.5')<M and 0<a1<M and a1<5
        eps=2/M*Q(-x0)**l*(1/(l*phi(x0))+a1+2)+A('1e-23')
        assert eps*h*h<A('1e-5'),(l,eps*h*h)
        # Uniform coarse entropy bound for all k in [l,h]
        g=2*A(h).log()
        z2=(g+2*A(-1).exp()-M*M+A('.51'))/(1-(1+g)/l)
        assert (1+z2.sqrt())*g.sqrt()/M<6
        print(l,h,upper(ratio),upper(v3),upper(eps*h*h),flush=True)
    assert l0==4000001
if __name__=='__main__':main()
