from joint_ten import common,T,rat,verify_curves
from array import array
from pathlib import Path
import sys
def calc(J,Q):
    n,a,mu,nu,D=common(10)
    assert n*(nu-1)/(n-1)<rat('1.926117')
    s=(T(10)/9).sqrt()
    A=array('q'); A.frombytes(Path('excess.bin').read_bytes())
    assert len(A)==((J*562+99)//100)*59*Q
    def Pu(i):return (s*i/(J*T(2).sqrt())).erf()/2
    def Tr(i):
       q=T(i)/(2*Q)
       return (-q).exp()*(1+q*(1+q*(T(1)/2+q/6)))
    V=[Tr(i)-Tr(i+1) for i in range(59*Q)]
    E=T(0)
    for i in range((J*562+99)//100):
       E+=10*(Pu(i+1)-Pu(i))*sum(v*A[i*59*Q+j] for j,v in enumerate(V))
    print(E/10**10)
    return E/10**10
if __name__=='__main__':
    verify_curves(10)
    assert calc(80,10)<rat('.000569')
