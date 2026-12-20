"""Directed end of the proof in the finite range. Run after generating all tables."""
from flint import arb as R,ctx
from fractions import Fraction as Q
from pathlib import Path
import csv, json, os
os.chdir(Path(__file__).resolve().parent)
if not __debug__:raise RuntimeError("Assertions must be enabled")
ctx.prec=160
def D(x):
    if isinstance(x,R):return x
    q=Q(x)
    return R(q.numerator)/q.denominator
def table(path):
    return {int(row["k"]):{j:D(t) for j,t in row.items()} for row in csv.DictReader(open(path))}
def W(path,h,d):
    row=json.load(open('width/'+path+'.json'))
    assert row['parameters'][:3]==[h,d,'1']
    return row['coeffs']
main=W('certified/d.05','.32','.05')
small=W('refined/h.28-d.13','.28','.13')
def lower(W,k):
    A,B,C,G=[D(W[str(k)][j]) for j in 'ABCD']
    assert B<0 and C>=0 and -B>R(2).sqrt()*C and G>0
    K=A+B/R(2).sqrt()+C/2
    assert K>0
    return K,G
slices=table('entry/slices.csv')
entry=table('entry/endgame.csv')
def calc(k):
    n=R(k-1);Kk=R(k)
    w=slices[k];r=Kk/(k-2)
    def up(key):return w[key]+R(0,'1e-12')
    mu=up('mu'); F=up('F'); m=mu*(Kk/n).sqrt(); M2=up('m2')
    lam=(M2-1)*n*n/(k*(n-1))
    a=(M2-1)*n/(k*mu)
    A=n*mu**2-w['L']*m/2
    B=(n**3-w['mass'])/k**2
    C=w['L']*m/2+F*w['disp']
    E=w['C']+w['tail']
    assert A>0 and B>0 and C>0 and E>0 and mu>2
    s=entry[k];v=s['v'];z=s['z'];xi=s['xi']
    assert v<D('.00047') and z<D('.0249') and xi<D('.00024')
    ed=(2+(k*v).sqrt())*v.sqrt()*n/(Kk.sqrt()*(1-xi))
    assert ed<D('.36')
    Z=D('.025');B0=D('.013');U=(R(2).sqrt()*B0*r*a+B0*B0/2).exp()
    assert Z/k<mu*B0/(n*U)
    # Testing against two row-rescaled score matrices.
    price=D('1.90' if k<=62 else '1.98' if k<=75 else '2.02')
    q=D('.832')-(n*price/(k*mu))**2/k*A/B
    assert q>0
    for j in [2,3]:
        u=(v*k).sqrt()
        assert j*u<D('.34')
        eta=j*j*q-(j-1)**2-C/A
        assert eta>0
        v=(E/A+D('3e-14'))/eta
    e=(2+(k*v).sqrt())*v.sqrt()*n/(Kk.sqrt()*(1-xi))
    assert e<D('.10'),(k,e)
    def end(T,t,u,h,d,e,cut,W):
        T,t,u,h,d,e,cut=map(D,[T,t,u,h,d,e,cut])
        w0,g0=lower(W,k)
        g=t*(1+u); sig=t*u/(1-t)
        assert 0<t<1 and 0<sig<1 and g*e<d and sig*r*e<1
        assert t*t*T+(r-1)*g*g*e*e<h*h
        K=w0*t
        beta=(g0*g*g/(t*k)-K*r/n**2-(1-t)/t*sig**2*r*U/n/(1+(1-sig*r*e).sqrt())**2)*n**2/k
        mass=(1-t)/t*n*U/(mu**2*k**2)
        mix=(abs(2*(1+u)-u*r*a)+u*r*R(2).sqrt()*B0)/(mu*k)
        V=D('1.001')**2/(1+(D('.999')*(1-k*e/n)).sqrt())**2
        if cut>0:
            A0=n*mu**2-lam*m*cut-D('3.86')*mu/2
            B1=D('.999')*n**3/k**2
            C0=lam*m*cut
            cost=D('3.86')*mu/(2*n)/(1+(1-T.sqrt()).sqrt())**2*D('1.001')
            phi=(-cut**2/2).exp()/(2*R.pi()).sqrt()
            Q=(cut/R(2).sqrt()).erfc()/2
            if cut<D('7'):
                err=lam*k*((1+cut**2)*Q-cut*phi)
                Tlow=D('.12')
            else:
                assert cut>D('7.5')*(Kk/n).sqrt()
                assert lam*Q*D('3.22')*4*(k/m)**2<D('.001')
                err=R(0);Tlow=T
        else:
            A0=A;B1=B;C0=C;err=E;Tlow=T;cost=R(0)
            assert beta>0
            assert K*T/n**2>mass*Z**2/(1-t)+beta*k*e**2/n**2
        assert (not cut>0 or A0+D("3.86")*mu/2<D("1.1")*A0) and A0>0 and B1>0 and C0>0 and 2*C0*V<A0
        values=[]
        for a0 in [A0*D('.999'),A0*D('1.001')]:
            assert B1>a0*mass
            eff=a0*beta-a0**2*mix**2/(4*(B1-a0*mass))*n**2/k-C0*V
            margin=(a0*K/n**2-cost)*Tlow-err
            assert eff>0 and margin>0,(k,cut,eff,margin)
            values.append(margin)
        return float(values[0])
    v1=end('.50','.45','.10','.32','.05','.10',0,main)
    v2=end('.51','.446','.09','.32','.05','.101','4.5',main)
    v3=end('.12','.76','.08','.28','.13','.101','7.6',small)
    print(k,*[round(float(x),10) for x in [v,e,v1,v2,v3]])
print('k, v upper, e upper, global margin, intermediate margin, small margin')
for k in range(51,92):calc(k)
print('All 41 cases passed.')
