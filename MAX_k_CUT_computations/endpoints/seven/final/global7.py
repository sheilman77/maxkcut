"""Seven-label global comparison. Run python global7.py 7 .58."""
from setup7 import *
from mono7 import extra
from perimeter import perimeter_rules
from functools import cache

@cache
def prices(k):
    rows={}
    for row in Path('fine103.txt').open():
        i,a,j,m,b=row.split()
        if int(i)!=k:continue
        assert a=='1.03' and m=='500' and int(j) not in rows
        rows[int(j)]=A(b).lower()
    assert sorted(rows)==list(range(-200,200))
    return {j:min(v for i,v in rows.items() if i>=j) for j in rows}

def lengths(s,e,v):
    # Enclose (r+1)/(1-xi) and prepare available rescalings for each panel.
    rad=(s.k*v).sqrt().min(1-((1-s.lam)*(1-e/s.p.sqrt())).sqrt())
    rad=rad.min(A('.25'));assert 0<rad<A('.26')
    rows=prices(s.k)
    mesh=160
    result=[]
    for i in range(-mesh//4,mesh//4):
        a=A(i)/mesh;b=A(i+1)/mesh
        if a>rad or a>A('.142') or b<-rad:continue
        a=a.max(-rad);b=b.min(rad).min(A('.142'))
        lower=(2+a)/(1+s.lam);upper=(2+b)/(1-s.lam)
        opts=[]
        for t in range(14,41,1):
            y=A(t)/10
            if not (a*y>A('-.4') and b*y<A('.4')):continue
            j=min(199,max(-200,int(float(a)*t*50)-2))
            while j<199 and A(j+1)/500<=a*y:j+=1
            if not A(j)/500<=a*y:continue
            opts.append((y,rows[j]*y*y-(y-1)**2))
        assert opts
        result.append((lower,upper,opts))
    return result

def bonus_test(s,H,v,L,el,e,debug):
    k,n,p,mu=s.k,s.n,s.p,s.mu
    widths=list(perimeter_rules(s,H,e,el,L))
    if not widths:return False
    rows=lengths(s,e,v)
    err=n*n*(2/mu*A('.097')**k*(1/(k*A('.171'))+A('2.26'))+A('1e-20'))
    delta=A('.001')
    best=-1e10
    assert rows
    for a,b,c,u,d,_,_,_ in (extra(s,L,H,e) or s.profiles[:1]):
        for num in (95,0,45,20,70,85,35,55,10,60,65,75,80,90,25,30,40,50,15,5):
            x=a*num/100
            J=(a-x)*(1+R(0,(A('1.02')*s.lam/4).upper()))
            assert J>0
            z1=2*u*A(k).sqrt(); z2=2*x*p*A('1.03')
            for t,beta,ell,er,eps,tg in widths:
                B=b-J*eps
                if not B>0:continue
                M=J*ell;D0=(1+delta)/(4*B)
                C1=(J*t).lower()
                C2=(k*J*beta-(1+1/delta)*(J*er)**2/(4*B)).lower()
                assert C1>0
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
                    d1=goal-cv.min(0)*(A(n)**2/k)*s.lam**2/(1-s.lam)**2
                    c2=(C2+cv).lower()
                    score=C1*L+c2*(el**2 if c2>=0 else e**2)-d1
                    if not score>0:break
                else:
                    return True
                best=max(best,float(score))
    if debug:print("failed supplemental test",float(L),float(H),float(el),float(e),best)
    return False

def cover_global(s,T,v,lo,el,e,depth=0):
    global count
    count+=1
    if s.r*el**2>T:return True
    if bonus_test(s,T,v,lo,el,e,depth>=17):return True
    if depth>=17:return False
    if 2*(T-lo)/T>(e-el)/e.max(A(".1")):
        m=(T+lo)/2
        return cover_global(s,T,v,m,el,e,depth+1) and cover_global(s,m,v,lo,el,e.min((m/s.r).sqrt()).upper(),depth+1)
    m=(el+e)/2
    return cover_global(s,T,v,lo,m,e,depth+1) and cover_global(s,T,v,lo,el,m,depth+1)

def globalx(k,boundary):
    global count
    count=0
    s=setup(k)
    from mono7 import s2
    def lower(e):return s2(boundary,A(e),A(".01155"),A(".01359"))
    assert A(".08995")*lower(".431").min(A(".25"))>A(".017")
    assert A(".10673")*lower(".398").min(A(".3025"))>A(".023")
    assert k==7
    assert len(s.rows)==3 and len(s.profiles)==1
    T,v=large(s)
    assert 0<boundary<T
    while T>boundary:
        lo=boundary.max(T*A('.65'))
        if lo.overlaps(boundary):lo=boundary
        v=rescale(s,T,v)
        assert cover_global(s,T,v,lo,A(0),ebound(s,v,s.lam))
        T=lo
    assert T.overlaps(boundary)
    print("Global comparison passed at",boundary,"in",count,"boxes.",flush=True)
    return rescale(s,boundary,v)
if __name__=="__main__":
    globalx(int(sys.argv[1]),A(sys.argv[2]))
