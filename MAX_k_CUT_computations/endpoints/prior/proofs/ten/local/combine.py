"""Combine the certified local bounds with the joint cubic and cross-term inputs."""
from small_coeff import *
from quadratic import omega_bound
import csv
ctx.prec=145
def up(y):
     d=10**12; b=int((y*d).upper().ceil().unique_fmpz())
     assert b>0 and num(F(b,d))>y
     return f"{b//d}.{b%d:012d}"
def down(y):
     d=10**12; b=int((y*d).lower().floor().unique_fmpz())
     assert b>0 and num(F(b,d))<y
     return f"{b//d}.{b%d:012d}"
def build(k):
    n=k-1
    M,U,W,R2=map(num,('5.62','6.13','4.12',2*k+39))
    x=num({11:'3.88',10:'3.78'}[k])
    joint=num({11:'2.15',10:'2.39'}[k])
    gamma=num('.807')
    mu,nu,_=common(k)
    s=(R(k)/n).sqrt();m=s*mu;la=n*(nu-1)/(n-1)
    eps,p=bad(k,M,W,U,R2)
    tau=num('1.88');eta=eps/tau;w=1-eta*(n-1)
    assert w>0 and 1+eta>w and eta>0
    V=k*k/(num('.8')*m*m)
    d0=(2*mu*V/n).sqrt()
    alpha=omega_bound(k,x)
    cd=la*alpha*d0/(2*s).sqrt()
    c1=la*V*(Phi(-x)+alpha/(d0*(2*s).sqrt()))
    A=1+(c1+eta*(n*n-n)-w*gamma)/(n*n)
    C0=la*x*m
    L=joint+(1+eta)*num('6.17')/n**2+eta*n*num('3.22')+(A-1)*2*n*mu+cd
    b=1-eta
    B=sq*p*((R(10).sqrt()/p).log()/num('.45')).sqrt()
    assert L>0 and L*eps/(2*n*mu*num('.05'))<2-tau-eps-num('.1')
    out=dict(k=k,mu_lo=down(mu),mu_hi=up(mu),nu_lo=down(nu),nu_hi=up(nu))
    vals=locals()
    for key in ('x','eps','p','B','A','C0','L','alpha','cd','c1'):
        out[key]=up(vals[key]+num('1e-14')) if key=='x' else up(vals[key])
    out['b']=down(b)
    for key in ('A','C0'):assert num(out[key])-num('1e-12')<vals[key]
    return out
if __name__=='__main__':
    rows=[build(k)for k in [11,10]]
    with open('local.csv','w') as out:
        w=csv.DictWriter(out,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
