"""Eight-label global comparison. Read the certified local moments, g80 and e2."""
from flint import arb as R,ctx
from pathlib import Path
from fractions import Fraction
import sys,csv,json
from types import SimpleNamespace
if not __debug__:raise RuntimeError("Enable asserts.")
ctx.prec=152
def A(w):
 if isinstance(w,R):return w
 f=Fraction(w)
 return R(f.numerator)/f.denominator
def ru(w,d=9):
 m=10**d
 q=int((w*m).upper().ceil().unique_fmpz())+1
 assert A(q)/m>w
 return A(q)/m
tiny=A('1e-12')
root2=A(2).sqrt()
def read(path):
 return {int(row['k']):SimpleNamespace(**{k:A(v) for k,v in row.items()}) for row in csv.DictReader(open(path))}
entries={8:SimpleNamespace(v=A('.004508'),z=A('.07969'),xi=A('.005923'),beta=A(0),theta=A(0),err=A(0))}
locals_=read('../local/local.csv')
tables={path.stem:json.load(open(path)) for path in sorted([Path("tables/e2.json")])}
def upper(v):return v.upper()
def setup(k):
 n=k-1; r=A(k)/(k-2);p=A(n)/k
 inp=entries[k];lc=locals_[k]
 mu=lc.mu_lo.union(lc.mu_hi)
 nu=lc.nu_lo.union(lc.nu_hi)
 lam2=n*(nu-1)/(n-1)
 ap=(nu-1)/mu
 F=mu**2/n
 rows=[]
 for name,tab in tables.items():
  h,d,b0=map(A,tab['parameters'][:3]);co=tab["coeffs"].get(str(k));
  if not co:continue
  K,G=[A(co[w]) for w in ('K','D')]
  assert h*h+d*d<1
  if K>0 and G>0:rows.append((h,d,b0,K,G,name))
 z=inp.z+root2*k*lc.p
 B0=ru(z*p/mu*A('1.2'),5)
 U=(root2*B0*r*ap+B0**2/2).exp()
 assert z*p*U<mu*B0 and mu>1
 row=read("g80.csv")[k]
 a,b,c,u,d=[getattr(row,x) for x in "ABCUE"]
 profiles=[(a.union(a-tiny).union(a+tiny), b-tiny,c+tiny,u.union(u-tiny).union(u+tiny),d+tiny,A(0),A(0),-2)]
 v=inp.v
 lam=v.max(inp.xi)
 beta=inp.beta
 price=mu*inp.theta.union(inp.theta-tiny)
 err=inp.err*n*n
 return SimpleNamespace(**locals())
def ebound(s,v,lam):return s.n*(v/s.k).sqrt()*(2+(s.k*v).sqrt())/(1-lam)
def rescale(s,T,v):
 return v
def large(s):
 k,n,p,r,mu,lam,inp=s.k,s.n,s.p,s.r,s.mu,s.lam,s.inp
 v=s.v
 limit=A(n)**2
 Zbar=inp.z*n/mu
 for x in (12,8,6,5,4,3,2):
  if limit<x*x:continue
  v=rescale(s,limit,v)
  e=ebound(s,v,lam)
  for h,d,b0,K,G,name in s.rows:
   t=h.min(d*x/e)*A('.9999')
   assert t>0 and t<x and t*e<=d*x and t<=h
   if not G*p*p>r*K/k:continue
   slope=t*K-p*s.U*Zbar**2/(t*k)
   if not slope>0:continue
   Y=slope*x-2*b0*p*e*Zbar
   if not Y>0:continue
   if any(a*(1-lam)*Y>d0+(c+u**2/b)*n*n*v for a,b,c,u,d0,*_ in s.profiles):
    limit=A(x*x);break
 return limit,rescale(s,limit,v)
