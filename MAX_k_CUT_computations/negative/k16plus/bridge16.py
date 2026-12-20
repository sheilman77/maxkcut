"""Extra entry and local scalar certificates for all correlations and k=16..50.
Run after baseline Parts I--VI. ROOT contains mid, big, above.
"""
import os, sys, importlib.util
from pathlib import Path
if not __debug__:raise RuntimeError("Do not turn off assertions")
if len(sys.argv) != 2:
    raise SystemExit(f"Usage: {Path(sys.argv[0]).name} ROOT  (directory containing big, above and mid)")
root = Path(sys.argv[1]).resolve()
os.chdir(root/'mid')
sys.path.insert(0,os.getcwd())
import finish as f
from finish import A,R,ru,root2
import shift.profile
# The optional shift estimate of the endpoint proof is never used.
shift.profile.extra=lambda *args: []
sys.path.insert(0,str(root/'mid'/'mid_entry'))
spec=importlib.util.spec_from_file_location('panel','mid_entry/finish.py')
panel=importlib.util.module_from_spec(spec)
spec.loader.exec_module(panel)
f.ctx.prec=152
panels=panel.get('mid_entry/all.log')
panels.update(panel.get('extra/all.log'))
phi=lambda x:(-x*x/2).exp()/(2*R.pi()).sqrt()
Q=lambda x:(x/root2).erfc()/2

def verify(k):
    s=f.setup(k)
    n,mu,m,F,p,lam=s.n,s.mu,s.mu/s.p.sqrt(),s.F,s.p,s.lam2
    tail=lambda h:k*((1+h*h)*Q(h)-h*phi(h))
    # Initial test in the existing panel bounds. There is no lower tail term.
    panel.startup(k) # Includes the entropy restriction to lengths below 6.
    h=A('3.20')
    C=h*lam*m/2
    E=(1-A(1)/k)/(2*n)+A('.5')/n**2+lam*tail(h)/2
    lo,hi,v,z,xi=panel.update(k,panels[k][0],(n*mu**2-C,A(n**3)/k**2,C,A(0),E))
    assert v>0 and xi>0 and z>0
    # Replace all input bounds that depended on the original entry profiles.
    s.v=ru(v,11)
    s.lam=ru(s.v.max(xi),11)
    s.inp.z=ru(z,11)
    assert s.lam<A('.02')
    znew=s.inp.z+root2*k*s.lc.p
    s.z=znew
    s.B0=ru(znew*p/mu*A('1.2'),5)
    s.U=(root2*s.B0*s.r*s.ap+s.B0**2/2).exp()
    assert znew*p*s.U<mu*s.B0
    # Refined upper bound for even energies beginning in degree four.
    h=A(4)
    cap=A('1.6') if k<18 else A('1.75') if k<24 else A('1.9') if k<36 else A('2.1')
    loss=m*(s.lam+s.v)/2
    anti=1-(m-loss-k*(phi(cap)-cap*Q(cap)))/cap
    A2=lam**2*k*(n-1)/(2*n**3)
    E2=A2-lam*(2*h*loss+tail(h))/n
    upper_even=(1+anti)/2-A(1)/k-E2
    assert 0<anti<1 and E2>0 and upper_even>0
    d=(upper_even/(2*n)+(A('.5')-F)/n**2+lam*tail(h)/2)/F
    c=h*lam*m/(2*n*mu**2)
    s.profiles=[(1-c,p**2,c,A(0),d,A(0),A(0),-9)]
    f.N=0
    T,v=f.large(s)
    boundary=A({16:'.35',17:'.36',18:'.37',19:'.37'}.get(k,'.42'))
    assert boundary<T
    while True:
        low=T*A('.65')
        last=not low>boundary
        if last:low=boundary
        v=f.rescale(s,T,v)
        assert f.cover(s,T,v,s.lam,s.profiles,low,A(0),f.ebound(s,v,s.lam),debug=True,limit=14)
        T=low
        if last:break
    v=f.rescale(s,T,v)
    H,v,rad,endpoint=f.phases(s,T,v,True)
    e=f.ebound(s,v,rad).min((H/s.r).sqrt()).upper()
    Ng=f.N
    assert f.cover(s,H,v,rad,endpoint,A(0),A(0),e,debug=True,limit=14)
    Np=f.N-Ng
    # Second local estimate has no cubic and no quadratic residual.
    tau=A('1.88' if k<18 else '1.6')
    eta=1-s.lc.b
    eps=eta*tau
    assert eps>0
    J=(lam*k/(n*mu))**2*(n-1)/(2*k)
    assert J>2*A('.14')/n
    x=A('6.10')/p.sqrt()
    c=lam*x*m/(2*n*mu**2)
    aa=1+eta*(1-A(1)/n)
    V0=k*k/(A('.7')*m**2)
    t=(A(4)/5).sqrt()
    assert 2<n*t
    L=A('1.85')+4*phi(A(0))/(2*n*t**4*(1-t*t).sqrt())+A('3.22')*lam*V0*Q(x)/2
    L+=A('3.22')*eta*n+2*n*mu*(aa-1)
    assert L<A('2.4')
    assert L*eps/(2*n*mu*A('.05'))<2-tau-eps-A('.1')
    interp=[(aa-c,s.p**2*s.lc.b,c,A(0),A(0),L,A(0),-1)]
    assert f.cover(s,H,v,rad,interp,A(0),A(0),e,debug=True,limit=14)
    Nq=f.N-Ng-Np
    print(k,Ng,Np,Nq,*(str(x.upper())for x in (s.lam,s.inp.z,d,L)),flush=True)
    return Ng,Np,Nq

if __name__=='__main__':
    print('k global endpoint_local new_local lam z E/F L')
    results=[verify(k) for k in range(16,51)]
    print('Total calls',*map(sum,zip(*results)))
