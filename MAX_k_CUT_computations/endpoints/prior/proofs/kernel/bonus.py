from flint import arb as A
from pathlib import Path
import csv
def read_rows(path):
    return {int(row['k']):tuple(A(row[j]) for j in ('A','B','C','U','E','tau','shift')) for row in csv.DictReader(open(path))}
def extra(s,L,H,e):
    k=s.k;n=s.n;p=s.p
    if not 9<=k<=15 or not L>A('.03') or not H<A('.85') or not e<A('.35') or not L>s.r*e**2:return []
    d=e/(n*p)
    a=e/A(2).sqrt()
    assert a<p/2
    ml=((L-s.r*e**2).sqrt()-e**2/(k*p*p))/(p+a)
    mu=(d*d+(((H+2*e**2/((k-2)*n*n)).sqrt()+e**2/(k*p*p))/(p-a))**2).sqrt()
    eps=1/A(n)+(mu**2+d**2)/2+d/p
    if not (ml>0 and eps<1):return []
    def res2(m):
        return m*m-((m*m+d*d/2)/(2*(1-eps**2)).sqrt()+d/(p*(1-eps).sqrt()))**2
    f=res2(ml).min(res2(mu))
    if not f>0:return []
    c=s.lam2/(A(2).sqrt()*n)*f.sqrt()
    result=[]
    for name in ['shift','seed','nonlinear']:
        row=read_rows(Path(__file__).with_name(name+'.csv'))
        if k not in row:continue
        a0,b0,c0,u0,d0,tau,shift=row[k]
        zs=(1+H.sqrt())/(p-e)
        R=shift/n*(k+A('.15')*zs)
        Aeff=c*(1-A('1.48')*tau)
        z=(Aeff-tau*A('.035'))/R
        if not z>0:continue
        bonus=(2*Aeff*z-R*z*z-2*tau*z*A('.013'))/s.F
        charge=22*tau*z*(A(k)/n).sqrt()/(n*s.mu)
        tiny=A('1e-12')
        aA=a0-charge
        if aA>tiny:result.append((aA.union(aA-tiny).union(aA+tiny),b0-tiny,c0+charge+tiny,u0.union(u0-tiny).union(u0+tiny),d0-bonus+tiny,A(0),A(0),-3))
    return result
