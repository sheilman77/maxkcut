"""Exact comparison for six nonnegative displacements via scaled Fenchel bounds."""
from fractions import Fraction as Q
from functools import lru_cache
from bisect import bisect_right
import sys,itertools,time
C=Q('0.470939')
assert C<4*Q('0.34312512')**2
def hull(items):
    h=[(Q(0),Q(0),Q(0))]
    for m,b in items:
        assert m>h[-1][1] and b>0
        s=(b-h[-1][2])/(m-h[-1][1])
        while s<=h[-1][0]:
            h.pop()
            s=(b-h[-1][2])/(m-h[-1][1])
        h.append((s,m,b))
    return h
def scaled(filename,g=Q('0.000002'),K=Q(12000)):
    assert 5*g**3*K**4 < 1
    raw=[]
    with open(filename) as f:
        for row in f:
            j,n,d=map(int,row.split())
            if j==0:continue
            m=Q(j,100)
            b=Q(-(-n*10**12//d),10**12)
            raw.append((m,b))
    h=hull(raw)
    for i,(x,m,b) in enumerate(h):
        if i+1<len(h) and h[i+1][0]<=g:continue
        assert m*max(g,x)>=2*b,(m,x,b)
    return hull([(m,max(b,m*m/(4*K))) for m,b in raw])
def prove(ops,D,scorefile='score-64.out',target=Q('0.0001')):
    D=Q(D)
    H=scaled(scorefile)
    X=[z for z,m,b in H]
    @lru_cache(None)
    def outcomes(l):
        assert l>0
        tot=D*l
        vv=[]
        for i,x in enumerate(X):
            if x>tot:break
            y=tot-x
            _,m,b=H[i]
            _,n,c=H[bisect_right(X,y)-1]
            E=C*(m*x-b+n*y-c)/D**2
            U=2*x*y/tot**2
            vv.append((E,U))
        return vv
    @lru_cache(None)
    def pair(lo,hi,d,a,b):
        assert d>0 and a>=b
        if lo==0:return -max(a,Q(0))*hi**2
        A=-hi**2*a;B=hi**2*(a-b)
        assert a>=0 and b>=0
        return A+min(d*e+B*u for e,u in outcomes(lo))
    use={};leaves=0;marg=Q(10**6)
    def rec(x,y,z,w,depth=0):
        nonlocal leaves,marg
        L=[x,z,max(Q(0),1-y-w)]
        U=[y,w,1-x-z]
        for j in range(3):
            if j:U[j]=min(U[j],U[j-1])
        for j in [1,0]:L[j]=max(L[j],L[j+1])
        if any(k>l for k,l in zip(L,U)) or sum(L)>1 or sum(U)<1:return True
        best=-100000
        for name,d,a,b,c in ops:
            v=sum(pair(L[i],U[i],d[i],a[i],b[i]) for i in range(3))
            for ct,(i,j) in zip(c,[(0,1),(0,2),(1,2)]):
                q=U if ct>0 else L
                v-=2*ct*q[i]*q[j]
            best=max(v,best)
            if v>target:
                use[name]=use.get(name,0)+1
                marg=min(marg,v)
                leaves+=1
                return True
        if depth>=42:
            print('Unresolved',tuple(map(float,L)),tuple(map(float,U)),float(best),flush=True)
            return False
        if y-x>=w-z:
            m=(x+y)/2
            return rec(x,m,z,w,depth+1) and rec(m,y,z,w,depth+1)
        m=(z+w)/2
        return rec(x,y,z,m,depth+1) and rec(x,y,m,w,depth+1)
    st=time.monotonic()
    ok=rec(Q(1,3),Q(1),Q(0),Q(1,2))
    print('radius',D,'passed',ok,'leaves',leaves,'use',use,'margin',float(marg),'seconds',time.monotonic()-st,flush=True)
    return ok
def operators():
    from certify import global_R,rational
    for name in ['T700','T701','T702']:
        op=rational(name+'.json')
        R=global_R(op['charges'])
        d=[1-x-Q('0.0055')/Q('.7') for x in op['kappa']]
        assert min(d)>0
        a=[max(R[i][i],R[5-i][5-i]) for i in range(3)]
        b=[max(Q(0),R[i][5-i]) for i in range(3)]
        c=[max(R[j][k] for j in [x,5-x] for k in [y,5-y]) for x,y in [(0,1),(0,2),(1,2)]]
        print(name, *[list(map(float,t)) for t in [d,a,b,c]])
        yield name,d,a,b,c
if __name__=='__main__':
    for d in sys.argv[1:] or ['.0097']:
        assert prove(list(operators()),d)
