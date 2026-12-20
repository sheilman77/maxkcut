from bparams import *
from functools import lru_cache
@lru_cache(None)
def getdata():
    rows,coeffs,binding=load()
    eps={}
    for line in Path('bfields.log').read_text().splitlines():
        fields=line.split()
        assert len(fields)==8  # Three certificate fields and five diagnostics.
        i,l,margin=map(int,fields[:3])
        assert (i,l) not in eps
        eps[i,l]=Q(margin,10**8)
    assert set(eps)=={(i,l)for i in epsilon for l in range(1,N)}
    coeffsa={i:{d:list(map(a,[x for row in M for x in row])) for d,M in C.items()} for i,C in coeffs.items()}
    sigmas={d:a(Q(4,3)/weights(d))*energy(d)for d in degrees}
    en={i:{d:a(Q(4,3)*trace(M))*energy(d)for d,M in C.items()}for i,C in coeffs.items()}
    ks={j:params_at(j)for j in range(1,N+1)}
    constants={}
    for i,j in binding.items():
       constants[i]=[]
       for l in ks:
          B=ks[l][0]
          z=a(0) if l==N else a(Q(epsilon[j])-eps[j,l])
          constants[i].append(z+sum(v*a(B[d]-1)for d,v in en[i].items()))
       assert constants[i][-1].contains(0)
    return rows,coeffsa,binding,ks,constants,sigmas
w=[1,1,1,2,2,2]
def margins(costs,lo,hi):
    rows,coeffsa,binding,ks,constants,sigmas=getdata()
    d=arb(0);linear=[arb(0)for _ in range(6)];mass=[arb(0) for _ in range(3)];F={}
    add=[arb(0)for _ in range(N)]
    for i,z in costs:
        assert 0<=i<len(rows) and rows[i]is not None and z>=0
        lam=a(z)
        const,A,E=rows[i]
        d+=lam*const
        for j in range(6):linear[j]+=lam*A[j]
        for j in range(3):mass[j]+=lam*E[j]
        if i<288:
            for j,v in enumerate(constants[i]):add[j]+=lam*v
            for k,M in coeffsa[i].items():
                if k not in F:F[k]=[arb(0)for _ in range(9)]
                for j in range(9):F[k][j]+=lam*M[j]
    for j in range(6):
        def val(x):return a(x)*linear[j]-a(aa*w[j]*x*x)
        d+=val(lo[j]).min(val(hi[j]))
    charges={k:sigmas[k]*sum(x*x for x in M) for k,M in F.items()}
    eta=sum(x*x for x in mass)/4
    return [d+c+add[j-1]-eta/b-sum(v*a(B[k]) for k,v in charges.items())for j,(B,b,c)in ks.items()]
def tree_iter():
    stream=iter(Path('closed_tree.txt').read_text().splitlines())
    def visit(lo,hi,dep=0):
        rec=next(stream).split()
        if rec[0]=='S':
            assert len(rec)==2
            j=int(rec[1]);assert 0<=j<6
            mid=(lo[j]+hi[j])/2
            u=hi.copy();u[j]=mid
            v=lo.copy();v[j]=mid
            yield from visit(lo,u,dep+1)
            yield from visit(v,hi,dep+1)
            return
        assert rec[0]=='L' and rec[1]=='0' and len(rec)==3+2*int(rec[2])
        yield lo,hi,list(zip(map(int,rec[3::2]),map(Q,rec[4::2])))
    O=(H-L)/2
    yield from visit([L]*3+[Q(0),Q(0),-O],[Q('.4')]*3+[O,O,O])
    assert next(stream,None)is None

def verify():
    # Every completion-of-squares inequality is tested separately.
    least=[arb(1) for _ in range(N)]
    leaves=0
    for lo,hi,terms in tree_iter():
        leaves+=1
        values=margins(terms,lo,hi)
        assert len(values)==N
        for i,v in enumerate(values):
            assert v>a('0.0000048'),(leaves,i,v)
            least[i]=least[i].min(v)
    assert leaves==2763
    print('Closed',leaves,'leaves in each of',N,'coefficient bounds')
    for j,v in enumerate(least):
        print('Bernstein index',j+1,'least margin',v.str(14))
if __name__=='__main__':verify()
