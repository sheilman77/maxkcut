"""Second score-hull and simplex comparison, with independently defined cells.
Use exact intersections of every pair of affine functions, and split the
sorted simplex into triangles rather than rectangles."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from pathlib import Path
def check(d0='.0097',src='score-64.out'):
    D=F(d0);R=F('0.470939');K=F(12000);g=F('.000002')
    assert 5*g**3*K**4<1
    L=[(F(0),F(0))]
    for row in Path(src).read_text().splitlines():
        j,n,d=map(int,row.split())
        if j==0:continue
        assert j==len(L)
        b=F(n,d)
        L.append((F(j,100),F((b*10**12).__ceil__(),10**12)))
    assert len(L)==81
    def segments(H):
        for i,(m,b) in enumerate(H):
            lo=max([F(0)]+[(b-d)/(m-n)for n,d in H[:i]])
            hi=min([(d-b)/(n-m)for n,d in H[i+1:]]+[F(10**15)])
            if lo<hi:yield lo,hi,m,b
    for l,h,m,b in segments(L):
        if h>g:assert m*max(l,g)>=2*b
    P=[(m,max(b,m*m/(4*K))) for m,b in L]
    breaks=sorted(set([F(0)]+[l/D for l,h,m,b in segments(P) if l<=D]))
    @lru_cache(None)
    def value(x):return R*max(m*D*x-b for m,b in P)/(D*D)
    @lru_cache(None)
    def candidates(l):
        xx=[x for x in breaks if x<=l]
        return [(value(x)+value(l-x),x*(l-x)/(l*l))for x in xx]
    @lru_cache(None)
    def pair(l,h,loss,a,b):
        coeff=1-F(loss)-F('.0055')/F('.7')
        a,b=F(a),F(b)
        assert 0<coeff<1 and a>=b>=0
        if l==0:return -a*h*h
        return min(coeff*v-(a-2*(a-b)*p)*h*h for v,p in candidates(l))
    import json
    ops=[]
    for name in ['T700','T701','T702']:
        data=json.loads(Path(name+'.json').read_text())
        R0=[list(map(F,row))for row in data['charges'][0]]
        R1=[F(row[0][0])for row in data['charges'][1:]]
        pairs=[((R0[i][i]+v)/2,max(F(0),(R0[i][i]-v)/2))for i,v in enumerate(R1)]
        op=[(F(loss),a,b)for loss,(a,b)in zip(data['kappa'],pairs)]
        op+=[R0[i][j]/2 for i,j in combinations(range(3),2)]
        ops.append(op)
    unit=(F(1),F(0),F(0));half=(F(1,2),F(1,2),F(0));third=(F(1,3),)*3
    stack=[(unit,half,third)];leaves=0;low=1
    def norm(a,b):return sum((x-y)**2 for x,y in zip(a,b))
    while stack:
        tri=stack.pop();l=list(map(min,zip(*tri)));h=list(map(max,zip(*tri)))
        def estimate(op):
            assert all(F(x)<0 for x in op[3:])
            return sum(pair(l[i],h[i],*op[i]) for i in range(3))-2*sum(F(x)*y*z for x,(y,z) in zip(op[3:],combinations(l,2)))
        score=max(map(estimate,ops))
        if score>F('.0001'):
            leaves+=1;low=min(low,score);continue
        x,y,z=max([tri,tri[1:]+tri[:1],tri[2:]+tri[:2]],key=lambda T:norm(*T[:2]))
        assert norm(x,y)>F(1,2**35)
        m=tuple((a+b)/2 for a,b in zip(x,y));stack.extend([(x,m,z),(m,y,z)])
    print(d0,leaves,'closed triangles, min normalized loss',float(low))
if __name__=='__main__':check();check('.010')
