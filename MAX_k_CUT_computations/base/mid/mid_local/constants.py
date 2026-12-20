"""Shared scalar estimates for the comparison in middle dimensions."""
from coeff import *
from itertools import combinations
from flint import arb_mat
def mat(lst):
    A=arb_mat(4,4)
    for i in range(4):A[i,i]=1
    for (i,j),w in zip(combinations(range(4),2),lst):
        A[i,j]=A[j,i]=num(w)/10000
    return A
S=mat([2602,-934,-1074,4620,-857,4919])
T=mat([3585,135,-1088,5255,-29,5256])
I=mat([0]*6)
for H in [num('.23')*I-num('1.07')*S+num('.975')*T,num('2.1')*I-T,num('2.1')*I-S]:
    for k in range(1,5):
        assert arb_mat([[H[i,j] for j in range(k)]for i in range(k)]).det()>0
for j in range(-6000,10000):
    l=num(j)/1000;u=num(j+1)/1000
    b=lam(l);v=u+lam(u)
    assert b*(v*(v+b)-1)<num('.31')
assert num(8)/6**3<num('.31') and 4*12**2*phi(num(10))<num('.31')
t=(R(5)/6).sqrt()
assert 4*p0/(t**5*(1-t*t).sqrt())<num('6.17')
print('Matrix and hazard bounds verified.')
