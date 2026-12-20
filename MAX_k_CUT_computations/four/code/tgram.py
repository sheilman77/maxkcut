"""Upper Gram for the normal Hermite polynomials anchored at zero.
The stored moments are in even orders 2..26. Odd moments vanish.
Use python tgram.py to regenerate tgram.json before calling Ugrams(level).
"""
from flint import arb,ctx
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from functools import lru_cache
import json,time
if not __debug__: raise RuntimeError('Python assertions are needed.')
HERE=Path(__file__).resolve().parent

def ar(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator

def ceil(t):
    return int(t.upper().ceil().unique_fmpz())

def panels():
    edges=[Q(j*j,128) for j in range(33)]+[Q(480)]
    result=[]
    for j,(a,b) in enumerate(zip(edges,edges[1:])):
        while a<b:
            c=min(b,a+(1+a)/18)
            m=(a+c)/2;h=(c-a)/2
            assert h*34<=1+m
            result.append((j,m,h))
            a=c
    return result

def odd_fact(i):
    return factorial(i)//(2**(i//2)*factorial(i//2))

def run(n=136):
    ctx.prec=528
    start=time.monotonic();vmax=ar(7)/10
    levels=[40,50,55,60,65,70]
    assert all(0<x<=70 for x in levels)
    assert (ar(8)/7).sqrt()-1 < ar('0.14')
    assert (ar(1)/8).exp()-1 < ar('0.14')
    assert 1-vmax-ar('0.14')*(1+vmax) > ar(1)/20
    R=panels();rule=[arb.legendre_p_root(n,k,weight=True) for k in range(n)]
    assert R[0][1]==R[0][2] and R[-1][1]+R[-1][2]==480
    for x,y in zip(R,R[1:]):assert x[1]+x[2]==y[1]-y[2]
    err=16*480*20*1100**12*(ar(1)/16)**n
    # tail <= (10/3)*960^12 exp(-420)/(7/8-12/480).
    err+=ar(10)/3*960**12*ar(-420).exp()/(ar(7)/8-ar(12)/480)
    assert err<ar(1)/2**350
    print("panels",len(R),"quadrature+tail error bound",err.str(8),flush=True)
    D={v:[[arb(0) for _ in range(13)] for j in range(33)] for v in levels}
    rtpi=arb.pi().sqrt()
    for j,m,h in R:
        m,h=ar(m),ar(h)
        for g,wt in rule:
            x=m+h*g
            assert x>0
            sx=x.sqrt()
            A=(2*arb.pi()).sqrt()*(x/8).sqrt().erf()/sx
            B=rtpi/2*sx.erf()/sx
            H=[wt*h*(-x).exp()]
            for k in range(12):
                H.append(H[-1]*(2*x))
            for v in levels:
                C=1/(A-(v*B)/100)
                assert C>0
                for k in range(13):
                    D[v][j][k]+=H[k]*C
    out={}
    assert 25*14*factorial(13)<2**64
    for v in levels:
        table=[[None]*13 for _ in range(33)]
        for k in range(13):
            H=arb(0)
            for j in range(32,-1,-1):
                H+=D[v][j][k]
                t=Q(ceil(H.mid()*2**324),2**324)
                assert abs(ar(t)-H)+err<ar(1)/2**320
                table[j][k]=str(t+Q(odd_fact(2*k+2),2**256))
        out[str(Q(v,100))]=table
    (HERE/'tgram.json').write_text(json.dumps(out,indent=1)+'\n')
    print('certified',len(out),'tables',time.monotonic()-start)
@lru_cache(None)
def He(n):
    if n==0:return (1,)
    q=[0]+list(He(n-1))
    if n>=2:
        for j,a in enumerate(He(n-2)):
            q[j]-=(n-1)*a
    return tuple(q)

def Ugrams(level):
    """(a,d) to 33 Arb entries, for 1<=a,d<=13 of the same parity."""
    table=json.loads((HERE/'tgram.json').read_text())[str(Q(level))]
    assert len(table)==33 and all(len(t)==13 for t in table)
    U={}
    for a in range(1,14):
        for d in range(a,14,2):
            Y=[0]*13
            for i,p in enumerate(He(a)):
                if not i or not p:continue
                for k,q in enumerate(He(d)):
                    if not k or not q:continue
                    assert (i+k)%2==0
                    Y[(i+k)//2-1]+=p*q
            norm=arb(factorial(a)*factorial(d)).sqrt()
            Z=[ar(sum(Q(t[j])*x for j,x in enumerate(Y) if x))/norm for t in table]
            U[a,d]=U[d,a]=Z
    return U

if __name__=='__main__':
    run()
    U=Ugrams(Q(7,10))
    print(U[1,1][0].str(20),U[1,1][32].str(20),U[13,13][0].str(20))
