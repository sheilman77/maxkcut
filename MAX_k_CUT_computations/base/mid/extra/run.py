from project import *
import sys
data=get('all.log');k=int(sys.argv[1]);dat=data[k]
D={}
from both import borell
I,H=startup(k)
t,hb,K,_=borell(k)
A,B,C,U,E=I
n,mu,F,*_=scores(k)
I=A+F-F/t**2,B-K/t**3/k**2,C,U,E-R('.5')+F-R('.5')/n**2+(hb-t*F)/t**3
lo,hi,v,z,xi=update(k,dat[0],I,H=H)
assert z<R('.20')
pr=['1.34','1.10','1.30','1.80','1.74','3.60','1.20']
val=quad(k,pr)
lo,hi,v,z,xi=reweight(k,dat[0],val,lo,hi)
assert lo>=50 and hi<=150
qs=[val];n,mu,F,m,*_=scores(k)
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
for j,(A,B,C,U,E) in enumerate(qs):
    for key,w in zip('ABCUE',[A/(n*mu**2),B/n,C/(n*mu**2),U/(n*mu),E/F]):
        res[key+str(j)]=upper(w,12)
wr=csv.DictWriter(sys.stdout,fieldnames=res.keys())
wr.writeheader();wr.writerow(res)
