from small_coeff import *
def omega_bound(k,x):
    n=k-1
    y=(x+(x*x+8).sqrt())/2
    low=4*(phi(x)-x*Phi(-x))
    high=((8*phi(y)*(y-x)**2).sqrt()+low.sqrt())**2
    # over intervals [x-j/20,x-(j-1)/20), plus [x,infty), weighted by a unit linear functional
    var=4*((1+x*x)*Phi(-x)-x*phi(x))
    assert var>0 and high>low>0
    def p(c):
        z=c*(R(k)/(n-1)).sqrt()
        return (n*Phi(-z)+z*phi(z)*n/(n-1)).min(R(1))
    # c<x implies h_i has negative sign on support of psi', so only V>0 matters.
    old=high
    out=high*p(x)
    for i in range(61):
        cur=low if i==0 else low.min(20*var/i)
        nextb=low.min(20*var/(i+1)) if i<60 else R(0)
        pr=p(x-num(i+1)/20).min(num('.5')) if i<60 else num('.5')
        out+=(cur-nextb)*pr
    return out.sqrt()
