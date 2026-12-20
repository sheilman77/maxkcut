"""Final interval comparison on 92..10^6 using the regenerated entry and width inequalities."""
from flint import arb as R,ctx
from pathlib import Path
import csv,os
os.chdir(Path(__file__).resolve().parent)
if not __debug__:raise RuntimeError("Run with assertions enabled")
ctx.prec=160
def table(file):
    return list(csv.DictReader(open(file)))
def rec(file):
    return {int(d['k']):{k:R(v)for k,v in d.items()}for d in table(file)}
s=rec('entry/slices.csv')
f=rec('entry/finish.csv')
assert s[1000]['mu']>R('3.001')
box=lambda x,y:R(x).union(R(y))
def compute(row,l,u):
    h,d,b,K,G=[R(row[j]) for j in ['h','d','b','K','D']]
    k=box(l,u);n=k-1
    # Enclose n/k without losing the dependence.
    p=1-1/k
    r=1+2/(k-2)
    if l<=1000:
        assert l==u
        assert f[l]['v']<R('.244') and f[l]['z']<R('.373') and f[l]['xi']<R('.18')
        mu=s[l]['mu']+R(0,'1e-12')
        a=(s[l]['m2']+R(0,'1e-12')-1)*p/mu
    else:
        mu=box(3,(2*k.log()).sqrt().upper())
        a=box(2,mu.upper())
    assert mu>2 and a>0
    Z=R('.38')
    B0=R('.5')/n
    U=(R(2).sqrt()*B0*r*a+B0*B0/2).exp()
    assert Z*U*p<R('.5')
    # Entry perturbations.
    ef=R('1.02')/n.sqrt()
    eg=R('1.03')/n.sqrt()
    assert (2+(R('.244')/(n*p)).sqrt())*R('.244').sqrt()/(1-R('.18')/n**2)<R('1.02')
    assert R('.8')/n**3<R('.01')
    assert R('.373')+R('.16')*n*k**R('-4.8')/mu<Z
    assert R('.244')/n**2+R('.2')/k**4<R('.001')
    assert R('1.6')/k**R('2.5')<R('.01')
    assert 2*R('.18')/(1+(1-R('.18')/n**2).sqrt())<R('.181')
    # Global test, tau=h/sqrt(T).
    P=G*p*p-r*K/k
    assert P>0 and h<R('.35').sqrt() and h*ef<R('.35').sqrt()*d
    gain=(h*K-Z**2/h*(b*b/(k*P)+U/n))*R('.35').sqrt()
    assert gain>R('.188'), (l,u,gain)

    # Local test, T<=.36.
    t=R('1.65')*h
    sig=R('.35')
    g=t+(1-t)*sig
    assert 0<t<1 and sig*r*eg<1 and g*eg<d
    assert t*t*R('.36')+(r-1)*g*g*eg**2<h*h
    q=(1-t)/t
    beta=G*g*g*p*p/t-t*K*r/k-q*sig**2*r*p*U/(1+(1-sig*r*eg).sqrt())**2
    ell=(abs(2*b*g-(1-t)*sig*r*a)+(1-t)*sig*r*R(2).sqrt()*B0)/t
    V=R('1.001')**2/(1+(R('.999')*(1-eg/p)).sqrt())**2
    H=R('3.8')*k.log().sqrt()
    assert R('3.8')*p.sqrt()>R('3.7')
    c=a*H/(p.sqrt()*(n-1))
    A=1-c-R('3.72')/(2*n*mu)
    # second-chaos tail: Q(H)<=exp(-H^2/2)
    assert 4*R('3.22')*R('1.02')*k**R('-5.22')<R('.001')
    assert A>0 and 1-c<R('1.1')*A and 2*c*V<A
    J=A*box('.999','1.001')
    B=R('.999')*p*p-J*q*U*p/k
    assert B>0
    eff=J*beta-c*V-J*J*ell*ell*p*p/(4*k*B)
    margin=J*t*K-R('3.72')*R('1.001')/(2*mu*(1+(1-R('.36').sqrt()).sqrt())**2)
    assert eff>0 and margin>0,(l,u,eff,margin)
    return gain.lower(), eff.lower(),margin.lower()
k0=92
for row in table('width/family.csv'):
    assert int(row['k0'])==k0
    k1=int(row['k1']);l=k0;arr=[]
    while l<=k1:
        u=l if l<=1000 else min(k1,l*103//100)
        arr.append(compute(row,l,u))
        l=u+1
    print(k0,k1,len(arr),*[round(float(min(row)),7) for row in zip(*arr)])
    k0=k1+1
assert k0==1000001
print('Complete.')

