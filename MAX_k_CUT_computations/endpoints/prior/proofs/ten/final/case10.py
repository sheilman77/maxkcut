"""Supplemental global estimate. Use the same input files as finish.py.
The only extra input is fine126.txt, made by fine.py 1.26 12 11 10."""
from finish import *
from bonus import extra
from perimeter import perimeter_rules
from functools import cache

@cache
def prices(k):
    rows={}
    for row in Path('fine126.txt').open():
        i,a,j,m,b=row.split()
        if int(i)!=k:continue
        assert a=='1.26' and m=='500'
        rows[int(j)]=A(b)
    assert sorted(rows)==list(range(-200,200))
    return {j:min(v for i,v in rows.items() if i>=j) for j in rows}

def lengths(s,e,v,lam):
    # Enclose (r+1)/(1-xi) and prepare available rescalings for each panel.
    rad=(s.k*v).sqrt().min(1-((1-lam)*(1-e/s.p.sqrt())).sqrt())
    assert 0<rad<A('.2')
    rows=prices(s.k)
    mesh=160
    result=[]
    for i in range(-mesh//5,mesh//5):
        a=A(i)/mesh;b=A(i+1)/mesh
        if a>rad or b<-rad:continue
        a=a.max(-rad);b=b.min(rad)
        lower=(2+a)/(1+lam);upper=(2+b)/(1-lam)
        opts=[]
        for t in range(20,49,2):
            y=A(t)/10
            if not (a*y>A('-.4') and b*y<A('.4')):continue
            j=min(199,max(-200,int(float(a)*t*50)-2))
            while j<199 and A(j+1)/500<=a*y:j+=1
            if not A(j)/500<=a*y:continue
            opts.append((y,rows[j]*y*y-(y-1)**2))
        assert opts
        result.append((lower,upper,opts))
    return result

def bonus_test(s,H,v,lam,profiles,L,el,e,debug):
    k,n,p,mu=s.k,s.n,s.p,s.mu
    widths=list(perimeter_rules(s,H,e,el,L))
    if not widths:return False
    rows=lengths(s,e,v,lam)
    err=n*n*(2/mu*A('.309')**k*(1/(k*A('.35'))+A('2.26'))+A('1e-20'))
    delta=A('.001')
    best=-1e10
    for a,b,c,u,d,L0,res,q in profiles[2:4]:
        local=q==-1
        R1=R2=A(0)
        if local:
            rho=A(n-1)/n;peak=(rho*H).sqrt()
            P=L0*(1+lam).sqrt()/(2*mu)
            g=1/(1+(1-peak).sqrt())**2
            gain=s.lam2**2/(2*k*p*p*mu**2*(1+A('.633')*e/p)**2)
            gamma=A('.02')
            R1=P*(rho*g+(1-rho)/4)-gain*(1-gamma)
            R2=gain*((1-gamma)*s.r+(e/(k*p**2))**2/gamma)
        for num in (25,40,55,15,35,20,30):
            x=a*num/100
            J=(a-x)*(1+R(0,(A('1.02')*lam/4).upper()))
            J-=L0/(2*n*mu)
            if not J>0:continue
            z1=2*u*A(k).sqrt(); z2=2*x*p*A('1.26')
            for t,beta,ell,er,eps,tg in widths:
                B=b-J*eps
                if not B>0:continue
                M=J*ell;D0=(1+delta)/(4*B)
                C1=(J*t-R1).lower()
                C2=(k*J*beta-R2-(1+1/delta)*(J*er)**2/(4*B)).lower()

                goal=d+x*err
                cv=R(100)
                for l,h,opts in rows:
                    m=None
                    for y,D in opts:
                        term=k*(x*D-c);coef=z1-z2*y
                        left=term-D0*(coef-M*l)**2
                        right=term-D0*(coef-M*h)**2
                        val=(left/l**2).min(right/h**2)
                        if not val>=0:val=val.min(val*h**2/l**2)
                        m=val.lower() if m is None else m.max(val.lower())
                    assert m is not None
                    cv=cv.min(m)
                    d1=goal-cv.min(0)*(A(n)**2/k)*lam**2/(1-lam)**2
                    c2=(C2+cv).lower()
                    score=C1*(L if C1>0 else H)+c2*(el**2 if c2>=0 else e**2)-d1
                    if not score>0:break
                else:
                    if score>0:return True
                best=max(best,float(score))
    if debug:print("failed supplemental test",float(L),float(H),float(el),float(e),best)
    return False

from g10 import gen,old
import finish as f
def gen0(s,e,v,lam,P):
 k=s.k;n=k-1;mu=s.mu
 a,b,c,u,d,L,gam,q=P[0]
 C=2*s.lam2*k/(n*n*mu**2)
 error=A('.027')*C*mu/(2*(A(k)/n).sqrt())
 out=[]
 for j in [3,2,A('2.5'),A('3.5')]:
   if not (v*k).sqrt()*j<A('.70'):continue
   for val,coef in [('1.16','.213')]:
    c1=c+error-C*(mu*j-A(coef)*j*j)
    u1=u-C*A(val)*mu*j/(2*A(k).sqrt())
    out.append((a-error,b,c1,u1,d+A('.00078'),L,gam,q))
 return P+out

def plus(s,H,v,lam,P,L,el,e,debug=False):
    profiles=(gen0(s,e,v,lam,P[:1]) if H<A('.19') else P[:1])+gen(s,e,v,lam,P[1:]) if P[0][-1]==-1 and L>0 else P
    if old(s,H,v,lam,profiles,L,el,e,False):return True
    if L>A('.10') and bonus_test(s,H,v,lam,profiles,L,el,e,debug):return True
    if debug:return old(s,H,v,lam,profiles,L,el,e,True)
    return False
f.cell=plus
if __name__=='__main__':
    s=setup(10)
    ss=setup(10);ss.lc=read("../local/strict.csv")[10]
    s.rows=[r for r in s.rows if r[-1] in ('w8','w9','w10','w11','w12','w13','f11','f10','f8','z1')]
    t=A(sys.argv[1])
    v=rescale(s,t,s.v)
    H,V,lam,P=phases(s,t,v,True);assert lam<A('.006')
    P=[phases(ss,t,v,True)[-1][0],P[0][:4]+(A('.002165'),)+P[0][5:]]
    f.N=0
    if len(sys.argv)>2:
        assert cover(s,H,V,lam,P,A(0),A(0),ebound(s,V,lam),debug=True,limit=19)
        print('pass',f.N)
    else:
        for q in ('.03','.06','.09','.12','.15','.17','.18','.19','.20','.21','.22','.23','.24','.25','.26','.27','.28','.29'):
            e=A(q)
            plus(s,H,V,lam,P,H-A('1e-4'),e-A('1e-4'),e,True)
