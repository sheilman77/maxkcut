"""Uniform local comparison for the tetrahedron. All tests use Arb and rational arithmetic.
Floating-point linear solves and Cholesky only nominate certificates."""
from certify import *
from exact_pd import check
from reduce_seg import prove
import scipy.linalg as sla
ctx.prec=256
base=Q(3,10)
level=Q(7,10)
NMAX=13
assert N==NMAX
segments=((0,60,0,60),(60,85,60,85),(85,95,85,100),(95,100,85,100))
paths={0:'plane_zero.json',60:'plane_60.json',85:'plane_85.json',100:'plane_extra.json'}
@lru_cache(None)
def pieces(path,sign):
    assert sign in [-1,1]
    assert raw_data(path)['mass_mixture']=='7/20'
    basis=[(a,b,c) for a,b,c in op.keys(N) if (-1)**(a+c+1)==sign]
    assert len(basis)==280
    idx={t:j for j,t in enumerate(basis)}
    out=[]
    for a in range(N+1):
        p=(a+int(sign==1))%2
        E=op.plane_indices(N-a,p)
        if not E:continue
        S=[idx[a,b,c] for b,c in E]
        W=planeblock(path,'pure' if a else '30,70',p)
        W=arb_mat([[W[b,c,d,e] for d,e in E] for b,c in E])
        T=arb_mat(len(S),len(S))
        for j in range(len(S)):T[j,j]=1
        scale=(1-base)*Q(3,5)**a if a else Q(1)
        out.append((S,scale,W,T))
    U=Ugrams(level)
    for par in (0,1):
        I=[j for j,(a,b,c) in enumerate(basis) if a and a%2==par]
        G=[planeblock(path,'bin'+str(k),basis[I[0]][2]%2) for k in range(33)]
        W=arb_mat(len(I),len(I))
        supp=set(I)
        for i,j in enumerate(I):
            a,b,c=basis[j]
            if par==0:supp.add(idx[0,b,c])
            for h in range(i,len(I)):
                d,e,f=basis[I[h]]
                W[i,h]=W[h,i]=sum(V[b,c,e,f]*z for V,z in zip(G,U[a,d]))
        S=sorted(supp)
        T=arb_mat(len(I),len(S))
        for i,j in enumerate(I):
            a,b,c=basis[j]
            T[i,S.index(j)]=1
            if par==0:T[i,S.index(idx[0,b,c])]=-op.He(a)[0]/arb(fac(a)).sqrt()
        out.append((S,base,W,T))
    return out

def metrics(segment,sign):
    l,u,L,U=map(lambda z:Q(z,100),segment)
    assert 0<=L<=l<u<=U<=1
    # Upper affine coefficients for reciprocal-score plane weights.
    s=lambda x:(1-ar(x)**2/9).sqrt()
    c=u if u==1 else (l+u)/2
    def blend(V,W,x):
        y=(ar(U)*(1-ar(x*c)/9)/s(c)-ar(x)*s(U))/(ar(U)*s(L)-ar(L)*s(U))
        z=ar((x-L)/(U-L))
        return V*y+W*z
    A=[arb_mat(280,280) for j in [0,1]]
    for (S,scale,V,T),(J,sc2,W,T2) in zip(pieces(paths[segment[2]],sign),pieces(paths[segment[3]],sign),strict=True):
        assert S==J and scale==sc2 and (T-T2).contains(arb_mat(T.nrows(),T.ncols()))
        Z=blend(V,W,c).inv()*T
        Zt=Z.transpose()
        for j,x in enumerate([l,u]):
            G=(Zt*T+T.transpose()*Z-Zt*blend(V,W,x)*Z)*ar(scale)
            for i,a in enumerate(S):
                for k,b in enumerate(S):A[j][a,b]+=G[i,k]
    return A

def local_noise(ch,n,x,u):
    H,C,C1=noise(ch)
    g=arb_mat(840,840)
    assert 0<=x<=u<=1 and u>0 and 0<=n<=3
    blocks=[[]for _ in range(N+1)]
    for j,(i,a,b,c)in enumerate(op.basis(ch,N)):blocks[a+b+c].append(j)
    for d,S in enumerate(blocks):
        m=d+n-1
        if m == -1:
            z=2-x
        else:
            z=x**m if m%2==0 else (1+(x/u-1)*m)*u**m
        # Even m are the adverse noise terms. Odd m include m=-1.
        z=ar(z*Q(-1,3)**n)
        for t in S:
            for k in S:g[t,k]=H[t,k]*z
    return g,C,C1

def nominate(A,ch):
    a=floating(A)
    i=normals(ch)
    j=np.delete(np.arange(840),i)
    T=a[np.ix_(j,i)]
    R=T.T@sla.solve(a[np.ix_(j,j)],T,assume_a='pos')-a[np.ix_(i,i)]
    R=(R+R.T)/2+.001*np.eye(len(i))
    return [[Q(round(v*10**7),10**7)for v in row]for row in R]

def prices(kappa,R):
    d=[1-x-Q('0.0055')/(1-base) for x in kappa]
    assert min(d)>0
    a=[max(R[i][i],R[5-i][5-i]) for i in range(3)]
    b=[max(Q(0),R[i][5-i]) for i in range(3)]
    c=[max(R[j][k] for j in [x,5-x] for k in [y,5-y]) for x,y in [(0,1),(0,2),(1,2)]]
    return d,a,b,c

def runsegment(seg):
    start=time.monotonic()
    print('Checking',seg,flush=True)
    m={s:metrics(seg,s)for s in [-1,1]}
    print('Dual Gram forms',seg,'seconds',round(time.monotonic()-start,3),flush=True)
    low=seg[1]<=60
    ops=[]
    for j in range(3):
        data=rational('T70%d.json'%(0 if low else j))
        assert data['p']==base and data['t']==level and data['h']==0 and data['th']==Q('7/20')
        if low:data['kappa']=[Q(v,1000)for v in [(880,880,880),(830,900,985),(830,985,985)][j]]
        assert len(data['kappa'])==3 and min(data['kappa'])>=Q(151,200)
        ops.append(data)
    S=[[[None]*4 for j in range(3)]for y in [0,1]]
    margins=[]
    for a0,ch in enumerate(op.CHARS):
        for y in [0,1]:
            def M(kappa):
                A=arb_mat(840,840)
                for j,(s,scale)in enumerate(zip(ch,kappa,strict=True)):
                    Z=m[s][y]*ar(scale)
                    for a in range(280):
                        for b in range(280):A[j*280+a,j*280+b]=Z[a,b]
                return A
            x=Q(seg[y],100);u=Q(seg[1],100)
            H,C,C1=local_noise(ch,0,x,u)
            for j,data in enumerate(ops):
                A=M(data['kappa'])-H
                V=arb_mat(840,840)
                lift(V,ch,data)
                A+=V*ar(Q(1,2)if low else 1)
                eliminate(A,C)
                R=nominate(A,ch)
                S[y][j][a0]=R
                pay(A,ch,R)
                eps=check(A)
                assert Q(eps)>0
                margins.append(eps)
                print(seg,a0,y,'operator',j,eps,'seconds',round(time.monotonic()-start,3),flush=True)
            A=M([Q(151,200)]*3)
            for n in [1,2,3]:
                H,C,C1=local_noise(ch,n,x,u)
                P=A-H
                if n==1:eliminate(P,C1)
                eps=check(P)
                assert Q(eps)>0
                margins.append(eps)
                print(seg,a0,y,'auxiliary',n,eps,'seconds',round(time.monotonic()-start,3),flush=True)
    assert len(margins)==48
    terms=[]
    for j,data in enumerate(ops):
        r,t=[global_R(S[y][j])for y in [0,1]]
        terms.append((j,[prices(data['kappa'],v) for v in [r,t]]))
    print('Segment',seg,'least PSD margin',min(map(Q,margins)),flush=True)
    assert prove(terms,'.0097','score-low.out' if low else 'score-all.out')
    Path('charges-%d.json'%seg[1]).write_text(json.dumps(dict(segment=seg,charges=S,terms=terms,margins=margins),default=str,indent=2)+'\n')
    print('Segment passed',seg,'seconds',round(time.monotonic()-start,3),flush=True)
if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    names = [str(seg[1]) for seg in segments]
    requested = sys.argv[1:] or names
    if len(set(requested))!=len(requested) or not set(requested)<=set(names):
        raise SystemExit('Choose distinct segment ends from '+', '.join(names))
    assert segments[0][0]==0 and segments[-1][1]==100
    assert all(x[1]==y[0] for x,y in zip(segments,segments[1:]))
    assert all(L<=l<u<=U for l,u,L,U in segments)
    verify_tail()
    for seg in segments:
        if str(seg[1]) in requested:
            runsegment(seg)
