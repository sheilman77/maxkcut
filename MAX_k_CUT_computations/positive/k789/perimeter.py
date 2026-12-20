"""Supplementary width bounds from interpolation of the edge lengths.
Inputs and outputs use the variables in the accompanying scalar check.
"""
from flint import arb as R

def perimeter_rules(s,H,e,el,L):
    if not (e>0 and L>e*e):return
    k,n,p,mu,U=s.k,s.n,s.p,s.mu,s.U
    root=R(2).sqrt()
    low=(L-e*e).sqrt()
    high=(H-el*el).sqrt()
    if not high>0:return
    alpha=1/(1+(1+H.sqrt().min((high+e)/root)).sqrt())**2
    a=alpha*(H+e*e*k/2)
    tmax=a/(4*k*n)
    if not 0<tmax<1:return
    C=(1-R(2)/k+R(2)/(k*k)).sqrt()/root
    D=(2-R(4)/k).sqrt()
    F=high*high/root+root*e*high+e*e/2
    v=(a*C).min(alpha*F)
    ratio=C.min(F/(L+k*el*el/2))
    for h,d,b,K,G,name in s.rows:
        if not high>h:continue
        rad=h*(1-tmax)
        lb=2*rad/(high+v+((high+v)**2-4*v*rad).sqrt())
        cap=(d*(1-tmax)-D*a/(4*k))/e
        if not cap>0:continue
        ub=2*h/(low-v+((low-v)**2+4*v*h).sqrt())
        ub=ub.min(cap).min(R(1))
        lb=lb.min(ub)
        if not lb>0:continue
        w=h.min(ub*(low-(1-ub)*v))
        if not w>0:continue
        z=n*s.z/mu
        c=p-K*w*ratio-2*D*p*p*G*ub*e-2*D*b*p*z/(k*(1-tmax).sqrt())
        if not c>0:continue
        gain=alpha*(1-ub)*c
        t=K*w/high
        offset=(G*p*p).min(alpha*c*(L/(k*e*e)+R(1)/2))
        beta=G*lb*p*p-t/k+gain/2+offset*(ub-lb)
        ell=2*b*p
        err=ell*(1/(1-tmax).sqrt()-1)
        eps=(1-lb)*U*p/(lb*k)
        yield t+gain,beta,ell,err,eps,(name,6,lb)
