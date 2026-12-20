"""Whole-space verification of tetrahedral affine score supports.
Dependencies: Python with python-flint, no SciPy, NumPy or optimization solver.
"""
from pathlib import Path
from itertools import combinations, permutations
from fractions import Fraction as F
from math import factorial
import json,sys,time,hashlib
from flint import arb,arb_poly,ctx
ctx.prec=384
def a(x):
    if type(x)==arb:return x
    v=F(x)
    return arb(v.numerator)/v.denominator
pi=arb.pi()
unit=1/(2*pi).sqrt()
X=arb_poly([0,1])
def phi(z):
    x=z*z/2
    assert x<6
    v=[unit]
    for j in range(1,97):v.extend([0,-x*v[-1]/j])
    return arb_poly(v)
err=a(F(6**97,factorial(97)))
assert err < a('1e-70')

def diff(x,y):return [v-w for v,w in zip(x,y)]
def dot(x,y):return sum(v*w for v,w in zip(x,y))
def orthant2(r):return arb(1)/4+r.asin()/(2*pi)
vertices=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
idx=range(4)
def support(A,e):
    A=[[a(x) for x in row] for row in A]
    e=list(map(a,e))
    v=[[dot(row,u)/2 for row in A] for u in vertices]
    q=[dot(u,e)/2 for u in vertices]
    h=arb(0)
    for i in idx:
        w=[diff(v[i],v[j]) for j in idx if i!=j]
        h+=q[i]*(arb(1)/8+sum((dot(u,y)/(dot(u,u)*dot(y,y)).sqrt()).asin() for u,y in combinations(w,2))/(4*pi))
    for i,j in combinations(idx,2):
        n=diff(v[i],v[j])
        L=dot(n,n).sqrt()
        n=[x/L for x in n]
        delta=q[i]-q[j]
        u=delta/L
        S=[];D=[]
        for k in idx:
            if k==i or k==j:continue
            t=diff(v[i],v[k]);m=dot(t,n)
            t=diff(t,[m*x for x in n])
            l=dot(t,t).sqrt()
            S.append([x/l for x in t]);D.append((q[i]-q[k]-u*m)/l)
        r=dot(S[0],S[1]); sd=(1-r*r).sqrt()
        p=orthant2(r)
        h+=L*unit*p
        dp=arb_poly([])
        for b,c in [D,D[::-1]]:
            d=(c-r*b)/sd
            dp+=b*phi(b)*(arb(1)/2+d*phi(d).integral())
        approx=phi(u)*(p+dp.integral())
        I=((1-X)*approx).integral()(arb(1))
        h+=delta*delta/L*(I+arb(0,(41*err).upper()))
    return h
def verify(rows):
    grouped={};forms=[]
    for i,row in enumerate(rows):
        A=tuple(tuple(map(F,z)) for z in row['A']); e=tuple(map(F,row['eta']))
        bound=F(row['support'])
        assert len(e)==len(A)==3 and all(len(z)==3 for z in A)
        assert all(A[k][l]==A[l][k] for k in range(3) for l in range(3))
        if (A,e) not in grouped:
            h=support(A,e)
            assert h.is_finite()
            forms.append(h)
            for p in permutations(range(3)):
                for s in vertices:
                    B=tuple(tuple(s[k]*s[l]*A[p[k]][p[l]] for l in range(3)) for k in range(3))
                    f=tuple(s[k]*e[p[k]] for k in range(3))
                    grouped[B,f]=h
        h=grouped[A,e]
        assert h<a(bound),(i,h,a(bound))
        slack=a(bound)-h
        low=min(low,float(slack.lower())) if i else float(slack.lower())
    print('Verified',len(rows),'rows in',len(forms),'orbits, minimum slack',low)
if __name__=='__main__':
    src=Path(sys.argv[1]) if len(sys.argv)>1 else Path('coefficients.json')
    t=time.time()
    d=json.loads(src.read_text())
    print('SHA256 of input',hashlib.sha256(src.read_bytes()).hexdigest())
    verify(d['price_rows'] if isinstance(d,dict) else d)
    print('Elapsed seconds',time.time()-t)
