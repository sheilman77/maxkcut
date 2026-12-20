"""Assemble centroid entry estimates. All certificates interpreted as decimals."""
from collections import defaultdict
import csv
from slice import *
def get(file):
    data=defaultdict(lambda: defaultdict(list))
    prices={}
    for line in open(file):
        k,l,x0,a0,a1,left,right,beta=line.split()
        assert prices.setdefault((k,l),(x0,a0,a1))==(x0,a0,a1)
        data[int(k)][int(l)].append((R(x0),R(a0),R(a1),int(left),int(right),R(beta)))
    for k in data:
        for j in range(3):
            rows=data[k][j]
            xl,xh=[(0,600),(50,150),(66,134)][j]
            for x0,a0,a1,l,h,beta in rows:
                assert l==xl and h>l
                assert beta>0 and a1>dataV(x0) and a1<2*a0
                xl=h
            assert xl==xh
    return data
def dataV(x):return x+phi(x)/Q(-x)
def startup(k):
    n,mu,F,m,p,f,A2,A3,c,lam,r,d,tail,Lt=scores(k)
    g=2*R(k).log()
    zsq=(k*g+2*k*(-R(1)).exp()-k*k*F+R(k*k)/(2*n)+R(k*k)/(2*n*n))/(n-g)
    assert zsq>0 and n>g and (1+zsq.sqrt())*g.sqrt()/m[1]<6
    h=R('2.6') if k<25 else R('2.95')
    E=R('.5')-F-A3+(R('.5')-1/R(k)-A2)/n+R('.5')/n**2+lam*k*((1+h*h)*Q(h)-h*phi(h))
    H=R('1.35') if k<25 else R(0)
    if k<25:
        a=(R(k)/n).sqrt()
        G=acb.integral(lambda z,_:k*phi(z)*Q(-z)**n*(H-a*z)**2,-14,H/a,rel_tol=R('1e-22'),abs_tol=R('1e-22')).real+R(0,'1e-27')
        E+=lam*G
    C=h*lam*m[1]
    return (n*mu**2-F-C,R(n**3)/k**2,C,R(0),E),H
def update(k,rows,data,ll=0,hh=600,H=R(0)):
    n,mu,F,m,p,f,A2,A3,c,lam,r,d,tail,Lt=scores(k)
    A,B,C,U,E=data
    assert A>0 and B>0 and C>0 and E>0
    x0,a0,a1,*_=rows[0]
    assert ll>=rows[0][3] and hh<=rows[-1][4]
    E+=A*(2/mu*Q(-x0)**k/(k*phi(x0))+R('1e-20'))
    C+=A*n/k*a1*Q(-x0)**k/mu
    lo=1000;hi=0
    v=R(0);z2=R(0)
    for _,_,_,l,h,beta in rows:
        if h<=ll or l>=hh: continue
        ell=R(l)/100;rr=R(h)/100
        if l<50:
            price=(a0/(1-ell)).union(a0/(1-rr)).min(a1)
        else:price=a1
        theta=n*price/(k*mu*R(k).sqrt())
        aa=A*beta-C;bb=B;ab=A*theta-U
        if H>m[1]*rr:
            tau=H-m[1]*rr
            aa+=lam*tau**2/(1-ell)**2
            ab+=lam*(2*H*tau-tau*tau)/(2*R(k).sqrt()*(1-rr))
        gp=aa-ab**2/bb
        assert aa>0 and gp>0,(k,l,h,gp)
        zm=bb-ab**2/aa
        assert zm>0
        vmax=E/gp
        zmax=E/zm
        if ell-1>(k*vmax).sqrt() or 1-rr>(k*vmax).sqrt():continue
        lo=min(lo,l);hi=max(hi,h)
        v=v.max(vmax);z2=z2.max(zmax)
    assert lo<hi
    xi=(E+(C+U*U/B)*v)/A
    return lo,hi,v,z2.sqrt(),xi
def profiles(k):
    # Price and moment choices rational in decimal notation.
    yield ['1.34','1.10','1.30','1.80','1.74','3.60','1.20'] if k==18 else ['1.30','1.20','1.8','1.60','1.74','3.55','1.20']
    t=min(1.95,1.55+.014*(k-20))
    vals=[t,min(2.24,1.48+.045*(k-18)),min(14,4.8+.61*(k-18)),1.75,1.75,3.5,1.085]
    yield [str(round(x,3))for x in vals]
    t=min(1.96,1.40+.016*(k-20))
    vals=[t,min(2.18,1.38+.038*(k-20)),min(13.6,3.8+.46*(k-20)),1.71,1.74,3.42,1.085]
    yield [str(round(x,3))for x in vals]
def order(k,dat,debug=False):
    n,mu,F,m,p,f,A2,A3,c,lam,r,d,tail,Lt=scores(k)
    init,H=startup(k)
    lo,hi,v,z,xi=update(k,dat[0],init,H=H)
    if debug:print(k,-1,lo,hi,*map(float,[v,z,xi]))
    qs=[]
    for j,pr in enumerate(profiles(k)):
        assert z<R(pr[-1])-1,(k,j,z)
        data=quad(k,pr)
        A,B,C,U,E=data
        l=2 if lo>=66 and hi<=134 else (1 if lo>=50 and hi<=150 else 0)
        lo,hi,v1,z1,xi1=update(k,dat[l],data,lo,hi)
        v=v.min(v1);z=z.min(z1);xi=xi.min(xi1)
        if debug:print(k,j,lo,hi,*map(float,[v,z,xi,E*n*n/A,C/A]))
        qs.append(data)
    assert lo>=50 and hi<=150
    beta=min([r[-1].lower()for r in dat[2]])
    x0,_,a1,*_=dat[2][0]
    theta=n*a1/(k*mu*R(k).sqrt())
    # Trial rows may have nonzero sum. Use the bound on individual prices.
    err=2/mu*Q(-x0)**k*(1/(k*phi(x0))+a1+1)+R('1e-20')
    res=dict(k=k,mu=upper(mu,12),m2=upper(m[2],12),v=upper(v,11),z=upper(z,11),xi=upper(xi,11),beta=-upper(-beta,9),theta=upper(theta,12),err=upper(err,15))
    for dia in (20,27,30,34,40,50):
        rows=dat[2 if dia<=34 else 1]
        x0,_,a1,*_=rows[0]
        assert dataV(x0)<2
        beta=min([r[-1].lower()for r in rows if r[3]<100+dia and r[4]>100-dia])
        theta=n*a1/(k*mu*R(k).sqrt())
        err=2/mu*Q(-x0)**k*(1/(k*phi(x0))+a1+1)+R('1e-20')
        res.update({'beta'+str(dia):-upper(-beta,9),'theta'+str(dia):upper(theta,12),'err'+str(dia):upper(err,15)})
    # Additional profiles reserving a portion of the second energy.
    for pr in list(profiles(k))[1:]:
        assert z<R(pr[-1])-1
        pr[0]=str(min(float(pr[0]),round(1.43+.015*(k-20),3)))
        qs.append(quad(k,pr,reserve=R('.35')))
    for j,(A,B,C,U,E) in enumerate(qs):
        for key,w in zip('ABCUE',[A/(n*mu**2),B/n,C/(n*mu**2),U/(n*mu),E/F]):
            res[key+str(j)]=upper(w,12)
    return res
if __name__=='__main__':
    data=get('all.log')
    for k in range(18,51):
        row=order(k,data[k],debug='-v' in sys.argv)
        if k==18:
            wr=csv.DictWriter(sys.stdout,fieldnames=row.keys())
            wr.writeheader()
        wr.writerow(row);sys.stdout.flush()
