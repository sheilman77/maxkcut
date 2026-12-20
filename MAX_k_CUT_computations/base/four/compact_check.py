"""Directed, solver-free verification of the unrestricted compact comparison.
Requires python-flint. Uses the independently certified assignment and price
supports supplied alongside this script. All displayed certificate decimals
are interpreted as rationals.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, permutations
from pathlib import Path
from math import gcd
import json, hashlib, time, sys
from flint import arb, acb, ctx
from moments import energy, a, alph
ctx.prec=400
pi=arb.pi()
t=Q(4657,5000)
rho=Q(1,3)
aa=1-rho*rho/t**2
bb=Q('2.97')
cc=Q('.26666288')
Dlo=Q('.0097')
L=Q('.156');H=Q('.6')
from extra import prepare, EXTRA
epsilon={0:'.020432',17:'.0004',188:'.006973',248:'.007471',260:'.006187',264:'.00209'}
epsilon.update({j:h for j,h,_ in EXTRA})
HERE=Path(__file__).resolve().parent
DATA=HERE/'coefficients.json'
if len(sys.argv)>1:DATA=Path(sys.argv[1])
def signed_budget():
    T=a(t)
    assert a(aa)<a('.872') and cc>=Q('.26666')
    z=arb(2).sqrt()*a('-1/2').erfinv()
    theta=T.asin()
    integral=acb.integral(lambda s,an:(-acb(z*z)/(1+s.sin())).exp(),-theta,theta)
    assert integral.is_finite() and integral.imag.contains(0)
    hh=integral.real/pi # Four times h_t(1/4)
    w=((1-T)/(1+T)).sqrt()
    hp=((w*z/arb(2).sqrt()).erf()-(z/w/arb(2).sqrt()).erf())/2
    C=4*(hp-hh)
    assert hp+C/2>0
    # The omitted signed tail is bounded using sum_d E_d <= 1.
    U=sum((-a(rho))**i*energy(i) for i in range(25))+a(rho)**25
    assert U<a('.142512135')
    cc_check=3*(a('1/4')-U)-hh/(9*T**3)
    bb_check=3-C/(9*T**3)
    assert cc_check>a(cc) and bb_check>a(bb)
    print('Checked U, c, b:',U.str(16),cc_check.str(16),bb_check.str(16))
def mat(M):
    M=tuple(tuple(map(Q,z)) for z in M)
    assert len(M)==3 and all(len(v)==3 for v in M)
    assert all(M[i][j]==M[j][i] for i in range(3) for j in range(3))
    return M
def params(v):
    C={int(d):mat(M) for d,M in v['coefficients'].items() if any(Q(x) for row in M for x in row)}
    Z=mat(v['calibration']);xi=tuple(map(Q,v.get('xi',[0]*3)))
    assert len(xi)==3 and all(2<=d<=14 and d!=3 for d in C)
    return C,Z,xi
def orbit(v):
    C,Z,xi=params(v)
    mats=[Z]+[C[d] for d in sorted(C)]
    def key(p,s):
        return tuple([xi[p[i]]*s[i] for i in range(3)]+[M[p[i]][p[j]]*s[i]*s[j] for M in mats for i in range(3) for j in range(3)])
    return tuple(sorted(C)),min(key(p,s) for p in permutations(range(3)) for s in product((-1,1),repeat=3) if s[0]*s[1]*s[2]==1)
def vec(M):
    return [M[i][i] for i in range(3)]+[2*M[0][1],2*M[0][2],2*M[1][2]]
def trace(M):return sum(M[i][i] for i in range(3))
def weights(d):
    z=rho**(d-1) if d%2==0 else rho**2*(t**(d-3)-rho**(d-3))
    assert z>0
    return z
def load():
    data=DATA.read_bytes()
    assert hashlib.sha256(data).hexdigest()=='da8a165c8dc0567f3823494f166874f4743d3be882b8d4ca9d2ea715d88359c2'
    fd=json.loads(data)
    prepare(fd)
    fields=fd['fields']; assert len(fields)==288 and len(fd['price_rows'])==5808
    eps={};families={}
    for i,value in epsilon.items():
        key=orbit(fields[i])
        if key not in eps or Q(value)<eps[key]:
            eps[key]=Q(value);families[key]=i
    rows=[];coeffs={};binding={}
    def add(d,A,E=(0,0,0)):
        assert len(A)==6 and len(E)==3
        rows.append((a(d),list(map(a,A)),list(map(a,E))))
    for j,v in enumerate(fields):
        key=orbit(v)
        if key not in eps:rows.append(None);continue
        C,Z,xi=params(v)
        en=sum(a(Q(4,3)*trace(M))*energy(d)for d,M in C.items())
        add(en-a(eps[key])-2*alph*a(trace(Z)),[2*x for x in vec(Z)],xi)
        coeffs[j]=C;binding[j]=families[key]
    add(a(Dlo)/alph-3*alph,[1,1,1,0,0,0])
    assert 3*alph**2<a('.354')
    add(3*alph-a('.354')/alph,[-1,-1,-1,0,0,0])
    add(0,[-1,1,0,0,0,0]);add(0,[0,-1,1,0,0,0])
    assert 1/(2*pi).sqrt()<a('.4')
    for j in range(3):add(-1/(2*pi).sqrt(),[int(i==j)for i in range(6)])
    for p in fd['price_rows']:add(-Q(p['support']),vec(mat(p['A'])),p['eta'])
    for x in product(range(-4,5),repeat=3):
        if x<=(0,0,0) or gcd(*x)!=1:continue
        norm=sum(y*y for y in x)
        v=vec([[Q(y*z,norm) for y in x]for z in x])
        add(L,[-z for z in v]);add(-H,v)
    assert len(rows)==6681
    return rows,coeffs,binding

def check(tree,margin='0.000005'):
    rows,coeffs,binding=load()
    w=[1,1,1,2,2,2]
    sigmas={d:a(Q(4,3)/weights(d))*energy(d) for d in range(2,15) if d!=3}
    basis={i:{d:list(map(a,[x for row in M for x in row])) for d,M in C.items()} for i,C in coeffs.items()}
    stream=iter(tree.read_text().splitlines())
    visited=0;leaves=0;mind=arb(1);height=0
    used=Counter();prices=set()
    def visit(lo,hi,dep=0):
        nonlocal visited,leaves,mind,height
        height=max(height,dep)
        rec=next(stream).split();visited+=1
        if rec[0]=='S':
            assert len(rec)==2
            j=int(rec[1]);assert 0<=j<6
            mid=(lo[j]+hi[j])/2
            u=hi.copy();u[j]=mid
            v=lo.copy();v[j]=mid
            visit(lo,u,dep+1);visit(v,hi,dep+1)
            return
        assert rec[0]=='L' and rec[1]=='0' and len(rec)==3+2*int(rec[2])
        leaves+=1
        d=a(cc);linear=[arb(0) for _ in range(6)];mass=[arb(0) for _ in range(3)]
        F={}
        for i,z in zip(map(int,rec[3::2]),map(Q,rec[4::2])):
            assert 0<=i<len(rows) and rows[i] is not None and z>=0
            lam=a(z)
            const,A,E=rows[i]
            d+=lam*const
            for j in range(6):linear[j]+=lam*A[j]
            for j in range(3):mass[j]+=lam*E[j]
            if i<288:
                used[binding[i]]+=1
                for k,M in basis[i].items():
                    if k not in F:F[k]=[arb(0)for _ in range(9)]
                    for j in range(9):F[k][j]+=lam*M[j]
            if 295<=i<6103:prices.add(i-295)
        # Reconstruct the entire vector-valued Hermite field before taking its norm.
        for k,M in F.items():d-=sigmas[k]*sum(x*x for x in M)
        d-=sum(x*x for x in mass)/(4*a(bb))
        for j in range(6):
            def val(x):return a(x)*linear[j]-a(aa*w[j]*x*x)
            d+=val(lo[j]).min(val(hi[j]))
        assert d>a(margin),(visited,d,lo,hi)
        mind=mind.min(d)
    O=(H-L)/2
    visit([L]*3+[Q(0),Q(0),-O],[Q('.4')]*3+[O,O,O])
    assert next(stream,None) is None and visited==2*leaves-1
    print('All',leaves,'closed leaves positive;',visited,'nodes; depth',height,'minimum',mind.str(16))
    print('Field representatives',sorted(used),'distinct affine prices',len(prices))
if __name__=='__main__':
    begin=time.monotonic()
    signed_budget()
    check(HERE/'closed_tree.txt')
    print('Elapsed seconds',time.monotonic()-begin)
