from math import factorial as fact
from functools import lru_cache
from flint import arb,ctx
from fractions import Fraction as Q
ctx.prec=400
def a(q):
    if isinstance(q,arb):return q
    q=Q(q);return arb(q.numerator)/q.denominator
pi=arb.pi();alph=(-a(1)/3).acos()/(pi*pi.sqrt())
@lru_cache(None)
def J(q,m):
    assert 2<=q<=4 and m>=0
    if m==0:return [None,None,alph/4,1/(4*pi*arb(3).sqrt()),1/(4*arb(2).sqrt()*pi*pi.sqrt())][q]
    return ((m-1)*J(q,m-2) if m>=2 else arb(0))/q+((4-q)*J(q+1,m-1) if q<4 else arb(0))/q
def mul(A,B):
    C=[0]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        for j,y in enumerate(B): C[i+j]+=x*y
    return C
@lru_cache(None)
def he(n):
    if n==0:return [1]
    p=[0]+he(n-1)
    if n>=2:
        for j,v in enumerate(he(n-2)):p[j]-=(n-1)*v
    return p
@lru_cache(None)
def moment(a,b,c,d):
    m=0; p=[1]
    for n in [b,c,d]:
        if n:p=mul(p,he(n-1));m+=1
    if m==0:return 3*sum(x*J(2,j) for j,x in enumerate(he(a-1)))
    return (-1)**m*sum(x*J(1+m,j) for j,x in enumerate(mul(he(a),p)))
@lru_cache(None)
def energy(n):
    if n==0:return arb(1)/4
    tot=arb(0)
    for d in range(n//3+1):
        for c in range(d,(n-d)//2+1):
            for b in range(c,n-d-c+1):
                a=n-d-c-b
                multiplicity=1 if d==b else (3 if d==c or b==c else 6)
                v=moment(a,b,c,d)
                tot+=4*multiplicity*v*v/(fact(a)*fact(b)*fact(c)*fact(d))
    return tot
if __name__=='__main__':
    import time
    st=time.monotonic()
    for i in range(15):print(i,float(energy(i)))
    U=sum((-a('1/3'))**i*energy(i) for i in range(41))+(1-sum(energy(i) for i in range(41)))*a('1/3')**41
    print('upper',U,'elapsed',time.monotonic()-st)
