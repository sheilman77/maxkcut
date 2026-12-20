"""Scalar comparisons after the width, entry and local estimates.
Use python-flint 0.9.0.  All proof comparisons are done by Arb.
Run from the directory containing this module.
"""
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
tables={path.stem:json.load(open(path)) for path in sorted(Path("tables").glob("*.json"))}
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
 profiles=[]
 v=inp.v
 lam=v.max(inp.xi)
 beta=inp.beta
 price=mu*inp.theta.union(inp.theta-tiny)
 err=inp.err*n*n
 return SimpleNamespace(**locals())
def ebound(s,v,lam):return s.n*(v/s.k).sqrt()*(2+(s.k*v).sqrt())/(1-lam)
def rescale(s,T,v):
 # These comparisons use the certified entry bound directly.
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
def phases(s,T,v,loc):
 n,k,p,mu,lc=s.n,s.k,s.p,s.mu,s.lc
 lam=s.lam
 profiles=s.profiles
 if loc:
  assert (1-lam)*(1-T.sqrt())>A('.0025')
  H=(s.F*(1-lam)).sqrt()
  pert=lc.B
  lam=ru(lam+2*pert/s.F,8)
  v=ru((v.sqrt()+pert/s.F.sqrt())**2,11)
  assert (k*v).sqrt()<A('.20' if k<18 else '.30')
  # center normalization and difference of two Gram matrices
  T=ru((T.sqrt()+4*n*pert/H)**2,8)
  assert T<1
  c=lc.C0/(n*mu**2)
  a=lc.A.union(lc.A-tiny)-c.union(c-2*tiny)
  profiles=[(a,lc.b*p*p,c,A(0),A(0),lc.L,A(1),-1)]
 assert lam<A('.006')
 return T,v,lam,profiles
def rules(s,H,e,el):
 # width witnesses. Decimals used only to nominate parameters.
 k,n,p,r,mu,ap,B0,U=s.k,s.n,s.p,s.r,s.mu,s.ap,s.B0,s.U
 w=H-r*el**2
 for h,d,b0,K,G,name in s.rows:
  if not w>0:continue
  for extra in ((0,1,2,3,4,5,6,7,8,9,10) if H<A('.04') else (0,1,2,3,4,5)):
   if extra and not e>0:continue
   if extra in (3,4,6,7,8,9,10) and not H<A(".8"):continue
   if extra in (1,2,5):
    q=[0,.55,1.35,0,0,.22][extra]
    theta=A(0)
   else:
    theta=A([0,0,0,11,6,0,8,10,12,15,20][extra])/10
    q=0
   if not 1-H.sqrt()>theta*r*e and extra in (3,4,6,7,8,9,10):continue
   ratio=1+theta+A(str(q))
   coeff=(r-1)*ratio**2-r
   if not (coeff<0 or coeff>=0):continue
   dnm=H+coeff*(el**2 if coeff<=0 else e**2)
   if not dnm>0:continue
   t=(h/dnm.sqrt()).min(d/(ratio*e)).min(1/(1+A(str(q))))
   t=A(int(float(t)*1000000-1))/1000000
   if not 0<t<1:continue
   g=t*ratio;sig=t*A(str(q))/(1-t)
   if not (sig>=0 and sig<=1 and sig*r*e<1 and g*e<=d and t*t*dnm<=h*h):continue
   beta=G*g*g*p*p/t-t*K*r/k-(1-t)/t*sig**2*r*p*U/(1+(1-sig*r*e).sqrt())**2
   if extra in (3,4,6,7,8,9,10):
    scl=A(n-1)/n
    den=(1-(scl*H).sqrt()).sqrt()+(1-(scl*H).sqrt()-theta*(scl*r).sqrt()*e).sqrt()
    beta-=A('1.003')*theta**2*r*p/den**2
   ell=(2*b0*ratio-A(str(q))*r*ap)*p
   err=A(str(q))*r*root2*B0*p
   eps=(1-t)*U*p/(t*k)
   yield t*K,beta,ell,err,eps,(name,extra,t)
def energies(s,H,v,lam,profiles,e,allow,Llow,el):
 k,n,p,r,mu=s.k,s.n,s.p,s.r,s.mu
 vl=(1-lam)/(1+(1+e/p).sqrt())**2
 vh=(1+lam)**2/(1+((1-lam)*(1-e/p)).sqrt())**2
 tau=(1-2*vl.sqrt()).max(2*vh.sqrt()-1)
 assert 0<vl<vh and lam<A('.02')
 # Only the unmodified quadratic form is used here. The separate
 # signed length comparison is implemented in bonus_test.
 assert (k*v).sqrt()<1
 for a,b,c,u,d,L,res,q in profiles:
  slope=0
  if q==-1:
   ff=A(n-1)/n
   slope=L*(1+lam).sqrt()/(2*mu)*(ff/(1+(1-(ff*H).sqrt()).sqrt())**2+(1-ff)/4)
  gain=res*s.lam2**2/(2*k*p*p*mu**2*(1+A('.633')*e/p)**2)
  delta=A('.01')
  superc=gain*(1-delta)
  loss=gain*(e/(k*p**2))**2/delta
  un=u*A(k).sqrt()
  err=(a/4+c.max(0)*vh*A('1.03'))*A('1.02')*lam
  J=a-L/(2*n*mu)+R(0,err.upper())
  if not (J>0 and b>0):continue
  Vcost=c.max(0)*vh+c.min(0)*vl
  yield J,un,tau*abs(un),b,Vcost,d,slope-superc,superc*r+loss,(q,0,0)
def cell(s,H,v,lam,profiles,L,el,e,debug=False):
 r,k=s.r,s.k
 if r*el**2>H:return True
 assert 0<e<s.p and H>0 and L>=0
 from perimeter import perimeter_rules
 cand=list(rules(s,H,e,el))+list(perimeter_rules(s,H,e,el,L))
 best=-1e10;arg=None
 for J,c0,c1,b,V,d,R1,R2,tag in energies(s,H,v,lam,profiles,e,L>0,L,el):
  for t,beta,ell,err,eps,tg in cand:
   if not b-J*eps>0:continue
   C1=(J*t-R1).lower()
   C2=(k*(J*beta-V)-R2-(abs(J*ell-c0)+J*err+c1)**2/(4*(b-J*eps))).lower()
   # Affine lower bound on polygon L <= T <= H, el² <= e² <= min(T/r,e0²)
   if L.is_zero():
    assert el.is_zero() or el>0
    if d.is_zero() and C1>0 and C1+C2/r>0:return True
    score=C1.min(C1+C2/r)*H-d
   else:
    if C2>=0:
     score=(L.max(r*el**2)*C1).min(H*C1)+el**2*C2-d
    else:
     l=L.max(r*el**2)
     def value(x):return C1*x+C2*(e**2).min(x/r)
     score=value(l).min(value(H)).min(value((r*e**2).max(l).min(H)))-d
    if score>0:return True
   if float(score)>best:
    best=float(score);arg=tag,tg[:2],float(tg[2]),float(C1),float(C2),float(d)
 if debug:print("FAILED",s.k,*(round(float(x),7) for x in [L,H,el,e,v]),best,arg,flush=True)
 return False
def cover(s,H,v,lam,profiles,L,el,e,depth=0,debug=False,limit=9):
 global N
 N+=1
 if cell(s,H,v,lam,profiles,L,el,e,depth>=limit and debug):return True
 if depth>=limit:return False
 def run(l,h,x,y):return cover(s,h,v,lam,profiles,l,x,y,depth+1,debug,limit)
 if (L.is_zero() or ((H-L)*3/H>(e-el)/e)) and (H-L)>A('.00001'):
  m=(H+L)/2
  return run(m,H,el,e) and run(L,m,el,e.min((m/s.r).sqrt()).upper())
 m=(el+e)/2
 return run(L,H,m,e) and run(L,H,el,m)
N=0
