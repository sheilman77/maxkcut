"""An independent positivity certificate at 192 bits.

Rebuild all 48 matrices directly from pair coordinates, monomial Gram
transforms and integrated covariance identities. Eliminate the polar
row by exact rank updates. Check diagonal dominance of an independently
preconditioned congruence. The floating inverse merely nominates a
dyadic matrix, whose invertibility follows if the congruence test passes.
"""
from independent_gram import bases,block
from independent_operator import ar,Q,keys,V,EDGES,flip,lift_physical,reduced,antirows
from flint import arb,arb_mat,ctx
from time import monotonic
from collections import defaultdict
from pathlib import Path
import numpy as np
import json
ctx.prec=192
def direct_projection(ch):
    b=[(i,*v)for i,p in enumerate(ch)for v in keys(13)if (-1)**(v[0]+v[2]+1)==p]
    assert len(b)==840
    z=defaultdict(dict)
    for j,(i,*v) in enumerate(b):
        for m,q in reduced(ch,i,v).items():
            z[m][j]=ar(abs(q)).sqrt()*(1 if q>0 else -1)
    H=defaultdict(int)
    for (i,*m),row in z.items():
        for j,x in row.items():
            for k,y in row.items():
                H[j,k]+=x*y*ar(-3*Q(-1,3)**sum(m))
    C=next(iter(antirows(ch,z).values()),{})
    E=next((row for (i,*m),row in z.items()if sum(m)==0),{})
    assert bool(C)==bool(E)==(ch!=V[0])
    return b,H,C,E
def eliminate(A,C):
    if not C:return A
    i=max(C,key=lambda i:float(abs(C[i])))
    assert abs(C[i])>0
    v={k:-x/C[i]for k,x in C.items()if k!=i}
    for j,x in v.items():
        for k,y in v.items():A[j,k]+=x*y*A[i,i]
        for k in range(840):
            if k==i:continue
            A[j,k]+=x*A[i,k]
            A[k,j]+=x*A[k,i]
    data=A.tolist()
    del data[i]
    for r in data:del r[i]
    return arb_mat(data)
def check(A,eps):
    n=A.nrows()
    for i in range(n):A[i,i]-=eps
    W=np.array(A.tolist(),dtype=float)
    assert np.max(np.abs(W-W.T))<1e-6
    L=np.linalg.cholesky((W+W.T)/2)
    Q0=arb_mat(np.linalg.inv(L).tolist())
    G=Q0*A*Q0.transpose()
    lo=None
    for i in range(n):
        gap=G[i,i]-sum(abs(G[i,j]) for j in range(n) if j!=i)
        assert gap>ar(Q(99,100)), (i,gap)
        lo=gap if lo is None else lo.min(gap)
    return float(lo.lower())
def native_data(name):
    data=json.loads(Path(name+'.json').read_text())
    assert list(map(Q,(data[k] for k in ['p','t','th','h'])))==[Q('.3'),Q('.7'),Q('7/20'),Q(0)]
    data['L']=[[[Q(x)for x in r]for r in block]for block in data['L']]
    return tuple(map(Q,data['kappa'])),data['charges'],lift_physical(data)
def verify_classes(classes):
    if not __debug__: raise RuntimeError("Enable assertions")
    start=monotonic()
    names=['T700','T701','T702']
    pkg=bases();M={p:block(pkg,p)for p in (-1,1)}
    del pkg
    ops={name:native_data(name)for name in names}
    margin=ar(Q(1,10**8))
    passed=0
    for ch_num in classes:
        ch=V[ch_num]
        basis,H,C,E=direct_projection(ch)
        ids={x:j for j,x in enumerate(basis)}
        for name in names:
            kappa,charges,lifts=ops[name]
            R=charges[ch_num]
            U=[ids[i,1,0,0]for i,s in enumerate(ch)if s==1]
            assert len(U)==len(R)
            B=arb_mat(840,840)
            for i,p in enumerate(ch):
                A=M[p]*ar(kappa[i])
                for j in range(280):
                    for k in range(280):B[280*i+j,280*i+k]=A[j,k]
            for n in (0,1,2,3):
                A=arb_mat(B)
                for (j,k),x in H.items():A[j,k]-=x*ar(Q(-1,3)**n)
                if n==0:
                    for i,W in enumerate(lifts):
                        for (v,w),x in W.items():
                            if (i,*v) in ids:A[ids[i,*v],ids[i,*w]]+=x
                    for j,r in enumerate(U):
                        for k,s in enumerate(U):A[r,s]+=ar(Q(R[j][k]))
                A=eliminate(A,C if n==0 else E if n==1 else {})
                val=check(A,margin)
                passed+=1
                print(passed,name,ch,n,round(val,9),round(monotonic()-start,1),flush=True)
                del A
            del B
    assert passed==12*len(classes)
    return passed

def main():
    import os
    if not __debug__: raise RuntimeError("Enable assertions")
    assert len(V)==4
    if os.environ.get("PARALLEL","0")=="1":
        from multiprocessing import get_context
        with get_context('spawn').Pool(4) as pool:
            counts=pool.map(verify_classes,[(j,) for j in range(4)])
        assert counts==[12]*4
    else:
        assert verify_classes(range(4))==48
    print('48 independent positive-definiteness checks passed after subtracting 1e-8 I.')
if __name__=='__main__':main()
