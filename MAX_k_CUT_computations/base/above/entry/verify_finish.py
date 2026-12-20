from verify_slices import *
from flint import arb as R,ctx
ctx.prec=128
def parse():
    raw={}
    for row in open('broad.log'):
        l,h,next0,x0,a0,a1,i,j,val=row.split()
        if int(l)>1000:continue
        for k in range(int(l),int(h)+1):
            raw.setdefault((k,bool(int(next0))),[]).append((x0,a0,a1,int(i),int(j),val))
    table={}
    for k in range(92,1001):
        for near in [False,True]:
            data=raw[k,near]
            ls=80 if near else 0
            for x0,a0,a1,i,j,beta in data:
                assert ls==i and j>i and R(beta)>R('.78' if near else '.35' if i>=20 and j<=200 else '.25'),(k,i,j,beta)
                assert (x0,a0,a1)==data[0][:3]
                ls=j
            assert ls==(120 if near else 600)
            table[k,near]=tuple(R(z) for z in data[0][:3])
    return table
def calc(row,k,t):
    n=k-1
    mu=row['mu']+R(0,'1e-12');F=mu*mu/n;m=mu*(R(k)/n).sqrt()
    A3=row['A3']+R(0,'1e-12')
    A2=row['A2']+R(0,'1e-12')
    d2=(row['m2']+R(0,'1e-12')-1)*n*n/(k*(n-1))
    g=2*R(k).log()
    z0sq=(k*g+2*k*(-R(1)).exp()-k*k*F+R(k*k)/(2*n)+R(k*k)/(2*n*n))/(n-g)
    assert z0sq>0 and n>g and (1+z0sq.sqrt())*g.sqrt()/m<6,(k,z0sq)
    h=g.sqrt()+R('.25');b0=R(n**3)/k**2
    for i in range(3):
        if i==0:
            E=R('.5')-F-A3+(R('.5')-1/R(k)-A2)/n+R('.5')/n**2
            E+=d2*k*((1+h*h)*Q(h)-h*phi(h))
            a=n*mu**2-F-h*d2*m;b=b0;c=h*d2*m
        else:
            E=row['C']+row['tail'];L=row['L']
            if i==1:
                tail=2*k*phi(R(6))/sqrt6
                cup=R(2)/sqrt6
                slope=R(33)/sqrt6
                mult=2*cup*R('1.12')/k+slope*delta+tail
                E+=cup**2*R('1.02')/k+mult*tail
                L+=mult*slope
            a=n*mu**2-L*m/2;b=b0-row['mass']/k**2;c=L*m/2+F*row['disp']
        near=i==2
        x0,a0,a1=t[k,near]
        assert 0<x0<2 and 0<a0*R('1.5')<R('.86')*mu and 0<a1<R('.86')*mu
        assert mu>2 and a1<3 and a0<2
        eps=2/mu*Q(-x0)**k*(1/(k*phi(x0))+a1+2)+R('1e-12')
        assert eps>0
        Eeff=E+a*eps
        beta=R('.78' if near else '.35' if i==1 else '.25')
        mix=R('.86')/R(k).sqrt()
        gain=a*beta-c-a*a*mix**2/b
        assert a>0 and b>0 and c>0 and Eeff>0 and gain>0,(k,gain)
        v=Eeff/gain
        z2=Eeff/(b-a*a*mix**2/(a*beta-c))
        xip=(E+c*v)/a
        delta=m*(xip+v)/2
        assert z2<R('.12')**2
        if i==0:assert k*v<R('.64'),(k,k*v)
        if i==1:
            p=m*R('.8')
            trap=(p*p+2)*phi(2*p)-2*p**3*Q(2*p)
            assert k*v<R('.04'),(k,k*v)
            assert (3*p*p-3)*m*(1-(k*v).sqrt())>2*p**3*(1+z2.sqrt())+k*trap,(k,k*v)
    assert Eeff/F<R(".128") and a/(n*mu**2)>R(".889") and b/n>R(".977") and c/a<R(".156")
    assert v*n*n<R(".244") and z2.sqrt()*n/mu<R(".373") and xip*n*n<R(".180") and delta*n*n/m<R(".212")
    return dict(k=k,ratio=upper(Eeff/F),a=upper(a/(n*mu**2)),b=upper(b/n),c=upper(c/a),amin=-upper(-a/(n*mu**2)),bmin=-upper(-b/n),v=upper(v*n*n),z=upper(z2.sqrt()*n/mu),xi=upper(xip*n*n),delta=upper(delta*n*n/m))
if __name__=='__main__':
    t=parse()
    for k,d in enumerate(csv.DictReader(open('slices.csv')),92):
        r={a:R(b) for a,b in d.items()}; assert r['k']==k
        result=calc(r,k,t)
        if k==92:
            writer=csv.DictWriter(sys.stdout,fieldnames=result.keys());writer.writeheader()
        writer.writerow(result)
    assert k==1000
