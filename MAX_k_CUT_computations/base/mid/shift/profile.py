from csv import DictReader
from pathlib import Path
from flint import arb as A

with Path(__file__).with_name("gain.csv").open(newline="") as source:
    (_row,)=DictReader(source)
assert _row["k"]=="16"


def extra(s,L,H,e):
    k=s.k;n=s.n;p=s.p
    if k!=16 or not L>A('.1') or not H<A('.60') or not e<A('.26') or not L>s.r*e**2:return []
    d=e/(n*p)
    a=e/A(2).sqrt()
    assert a<p/2
    ml=((L-s.r*e**2).sqrt()-e**2/(k*p*p))/(p+a)
    mu=(d*d+(((H+2*e**2/((k-2)*n*n)).sqrt()+e**2/(k*p*p))/(p-a))**2).sqrt()
    w=( ((mu**2+d**2)/2).sqrt() )
    den=1-A(1)/n-w*w-d/p
    if not (ml>0 and den>0):return []
    f=1-(w+d/(p*ml))**2/den
    if not f>0:return []
    c=s.lam2/(A(2).sqrt()*n)*ml*f.sqrt()
    t=A('1.193')
    aa=t*n/(n+1-t*t)
    bb=n*(t*t-1)/(n+1-t*t)
    zz=2*((n-aa*t)**2/(n-2*t*t)-n)+2*aa**2/(A('.01')*(n-2*t*t)**2)
    assert (1+H.sqrt())/(p-e)<3
    R=(n+bb)*k+3*(zz-2*bb).max(0)
    z=A('.0022')
    bonus=(2*(n+bb)*c*z-R*z*z-2*aa*z*A('.016'))/s.F
    charge=44*aa*z*(A(k)/n).sqrt()/(n*s.mu)
    tiny=A('1e-12')
    a0,b0,c0,u0,d0=(A(_row[key]) for key in 'ABCUE')
    aA=a0-charge
    return [(aA.union(aA-tiny).union(aA+tiny),b0-tiny,c0+charge+tiny,u0.union(u0-tiny).union(u0+tiny),d0-bonus+tiny,A(0),A(0),-3)]
