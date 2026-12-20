"""Compare all metric entries with direct monomial transforms on the
complete plane basis and the complete anchored normal basis."""
from independent_operator import ar,Q,he,fac,keys,close
from flint import arb,arb_mat,ctx
import json
from pathlib import Path
import gram4 as test
ctx.prec=256
def bases():
    table=json.loads(Path('plane_extra.json').read_text())
    assert table['mass_mixture']=='7/20' and table['pure_s']=='3/5'
    raw=json.loads(Path('tgram.json').read_text())['7/10']
    B=[(b,c)for a,b,c in keys(13)if not a]
    assert len(B)==105
    H=arb_mat([[he(b).get(r,0)*he(c).get(s,0)/arb(fac(b)*fac(c)).sqrt()for r,s in B]for b,c in B])
    def conv(tab):
        W={(i,j):ar(Q(tab[f'{i},{j}'])) if j%2==0 else arb(0)for i in range(27)for j in range(27-i)}
        A=arb_mat([[W[i+k,j+l]for k,l in B] for i,j in B])
        return H*A*H.transpose()
    V=[conv(table['raw_bins'][str(j)])for j in range(33)]
    Wa=conv(table['pure'])
    W0=conv(table['mass_profiles']['30,70'])
    A=range(1,14)
    Hp=arb_mat([[he(a).get(r,0)/arb(fac(a)).sqrt()for r in A]for a in A])
    U=[Hp*arb_mat([[ar(Q(t[(a+r)//2-1]))if(a+r)%2==0 else arb(0)for r in A]for a in A])*Hp.transpose() for t in raw]
    return {v:j for j,v in enumerate(B)},W0,Wa,V,U
def block(pack,sign):
    B,W0,Wa,V,U=pack
    local=[(a,B[b,c])for a,b,c in keys(13)if (-1)**(a+c+1)==sign]
    assert len(local)==280
    lam=ar(Q(7,10));s=ar(Q(3,5))
    G=arb_mat(280,280)
    anchored=[(a,p)for a,p in local if a]
    n=len(anchored)
    T=arb_mat(n,280);J=arb_mat(n,n)
    for j,(a,p) in enumerate(local):
        for k,(d,q) in enumerate(local):
            if a==d:G[j,k]=Wa[p,q]/(lam*s**a)if a else W0[p,q]
    for j,(a,p) in enumerate(anchored):
        T[j,local.index((a,p))]=1
        if a%2==0:T[j,local.index((0,p))]=-he(a).get(0,0)/arb(fac(a)).sqrt()
        for k,(d,q) in enumerate(anchored):
            J[j,k]=sum(A[p,q]*Z[a-1,d-1]for A,Z in zip(V,U))
    return G.inv()+(1-lam)*T.transpose()*J.inv()*T
def verify():
    pack=bases();out={}
    for sign in [-1,1]:
        A=block(pack,sign)
        G=test.mixblock('plane_extra.json',Q(3,10),Q(7,10),sign)
        assert A.nrows()==G.nrows()==280
        for x,y in zip(A,G):close(x,y)
        out[sign]=A
        print(sign,'all',280**2,'metric entries verified.')
    return out
if __name__=='__main__':verify()
