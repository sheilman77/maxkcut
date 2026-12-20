from flint import arb as A
from pathlib import Path
import csv
def read_rows(path):
    return {int(row['k']):tuple(A(row[j]) for j in ('A','B','C','U','E','tau','shift')) for row in csv.DictReader(open(path))}
def extra(s,L,H,e):
    k=s.k;n=s.n;p=s.p
    assert k==7
    if not L>A('.03') or not H<A('.85') or not e<A('.35') or not L>s.r*e**2:return []
    d=e/(n*p)
    a=e*A('.598')
    assert A('2.4')*a<p
    ml=((L-s.r*e**2).sqrt()-e**2/(k*p*p))/(p+A('.598')*e)
    mu=(d*d+(((H+2*e**2/((k-2)*n*n)).sqrt()+e**2/(k*p*p))/(p-a))**2).sqrt()
    top=((H)/2-p/k).max(0)/(p-a)**2+2/(k*(p-p.sqrt()*e))
    eps=top.min(1/A(n)+(mu**2+d**2)/2+d/p)
    if not (ml>0 and eps<1):return []
    def panel(l,h):
        eps=top.min(1/A(n)+(h+d*d)/2+d/p)
        def f0(y):return y-((y+d*d/2)/(2*(1-eps**2)).sqrt()+d/(p*(1-eps).sqrt()))**2
        B=A(k)/n+l
        C=A(k)/(1-1/A(n))+(h+((h+d*d/2)/A(2).sqrt()+d/p)**2/(1-eps))/(1-1/A(n))**2
        assert C>k+B/2
        R1=(k*p-C+2*(C-k)**2/(2*C-2*k-B))/p**2
        R2=(B/(1+eps)-1)/p**2
        return f0(l).min(f0(h)).max(R1).max(R2)
    f=A(10)
    count=40
    for i in range(count):
        l=((count-i)*ml**2+i*mu**2)/count
        h=((count-i-1)*ml**2+(i+1)*mu**2)/count
        f=f.min(panel(l,h))
    if not f>0:return []
    c=s.lam2/(A(2).sqrt()*n)*f.sqrt()
    result=[]
    for name in ['t71']:
        row=read_rows(Path(__file__).with_name(name+'.ucsv'))
        if k not in row:continue
        a0,b0,c0,u0,d0,tau,shift=row[k]
        zs=(1+H.sqrt())/(p-e)
        R=shift/n*(k+A('.15')*zs)
        Aeff=c*(1-A('1.48')*tau-shift*A('.65')/(6*k*(s.lam2/(A(2).sqrt()*n))*A(n-1).sqrt()))
        z=(Aeff-tau*A('.035'))/R
        if not z>0:continue
        bonus=(2*Aeff*z-R*z*z-2*tau*z*A('.013'))/s.F
        charge=22*tau*z*(A(k)/n).sqrt()/(n*s.mu)
        tiny=A('1e-12')
        aA=a0-charge
        if aA>tiny:result.append((aA.union(aA-tiny).union(aA+tiny),b0-tiny,c0+charge+tiny,u0.union(u0-tiny).union(u0+tiny),d0-bonus+tiny,A(0),A(0),-3))
    return result
