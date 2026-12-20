"""Enclose the signed score for every t in [0,1] and k=51,...,91."""
from pathlib import Path
import sys
if len(sys.argv) != 2:
    raise SystemExit(f"Usage: {Path(sys.argv[0]).name} ROOT  (directory containing big, above and mid)")
root = Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root/'big'))
from cross import *

def theta_coef(k,coeff,N):
    """Ratio of new to old positive polynomial weights as t ranges from 0 to 1."""
    out={}
    for (b,p),x in coeff.items():
        j=b+sum(p)
        exps={j+2*i-3:Q(2,(k-1)**(j+2*i-3))*Q(prod(j+2*l for l in range(i)),2**i*fac(i))
              for i in range((N-j)//2+1) if j+2*i>=3}
        total=sum(exps.values())
        assert total>0
        out[b,p]=x*ib(exps.get(0,0)/total,Q(1))
    return out

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Do not turn off assertions")
    N=10
    kmin,kmax=51,91
    U=moments(N,kmin,kmax)
    S=0
    for k in range(kmin,kmax+1):
        c=coeffs(k,U[k],N)
        o=range_bound(k,N,theta_coef(k,c,N),Q('0.56'))
        S+=o['leaves']
        print(o,flush=True)
    print('Total leaves',S)
