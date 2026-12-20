"""Certify a dyadic Cholesky witness by exact integer multiplication and Arb."""
from certify import floating,check as fallback,lb,Q,np,arb,arb_mat
from flint import fmpz_mat

def check(A):
    a=floating(A)
    eig=float(np.linalg.eigvalsh(a)[0])
    assert eig>0,eig
    L=np.linalg.cholesky(a-eig/3*np.eye(len(a)))
    B=np.rint(np.ldexp(L,50))
    if np.max(np.abs(B))>=2**63:return fallback(A)
    Z=fmpz_mat(B.astype(np.int64).tolist())
    D=A-arb_mat(Z*Z.transpose())*arb(2)**(-100)
    lo=arb(1)
    for i in range(len(a)):
        gap=D[i,i]-sum(abs(D[i,j])for j in range(len(a)) if i!=j)
        if not gap>0:return fallback(A)
        lo=lo.min(gap)
    return str(Q(lb(lo)*10**16//1,10**16))
