from common import common,T,rat
from array import array
from pathlib import Path
import sys
from subprocess import run
def calc(k,J,Q,x,L,ell):
    run(['./b%d'%k,*map(str,(J,Q,x,L,ell))],check=True)
    n=k-1;R=2*k+39
    s=(T(k)/n).sqrt()
    A=array('q'); A.frombytes(Path('e%d.bin'%k).read_bytes())
    assert len(A)==((J*562+99)//100)*R*Q
    def Pu(i):return (s*i/(J*T(2).sqrt())).erf()/2
    def Tr(i):
       q=T(i)/(2*Q)
       return q.gamma_upper(T(k-2)/2,regularized=1)
    V=[Tr(i)-Tr(i+1) for i in range(R*Q)]
    E=T(0)
    for i in range((J*562+99)//100):
       E+=k*(Pu(i+1)-Pu(i))*sum(v*A[i*R*Q+j] for j,v in enumerate(V))
    E=E/10**10
    print(k,J,Q,x,L,ell,E,flush=True)
    return E
if __name__=='__main__':
 k,J,Q=map(int,sys.argv[1:4])
 ell='.715'if k==9 else '.75'
 for pair in sys.argv[4:]:
    x,L=pair.split(',')
    calc(k,J,Q,x,L,ell)
