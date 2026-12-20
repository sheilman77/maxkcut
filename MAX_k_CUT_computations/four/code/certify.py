"""Proof of the four active and twelve auxiliary matrix inequalities per operator."""
from gram4 import *
if not __debug__: raise RuntimeError("Enable assertion checks")
def shift(a,b,c):
    if a:yield (a-1,b,c),arb(a).sqrt()
    yield (a+1,b,c),arb(a+1).sqrt()
def mult(a,d):
    return [(a+d-2*j,arb(comb(a,j)*comb(d,j)*comb(a+d-2*j,a-j)).sqrt()) for j in range(min(a,d)+1)]
def product_rule(v,w):
    for (a,r),(b,s),(c,t) in product(*(mult(i,j) for i,j in zip(v,w))):
        for idx,u in shift(a,b,c):
            yield idx,r*s*t*u
def lift(A,ch,data):
    d=data['deg'];assert d==3
    B={key:j for j,key in enumerate(op.basis(ch,N))}
    for i in range(3):
        for z in (0,1):
            S=[key for key in op.keys(d) if sum(key)>0 and (key[0]+key[2])%2==z]
            L=arb_mat([[ar(y) for y in row] for row in data['L'][2*i+z]])
            assert L.nrows()==len(S)
            U=L*L.transpose()
            for k,v in enumerate(S):
                for l,w in enumerate(S):
                    c=U[k,l]
                    if ch[i]==(-1)**z:
                        for r,x in shift(*v):
                            for s,y in shift(*w):
                                A[B[i,*r],B[i,*s]]+=c*x*y
                    if ch[i]==1:
                        j=B[i,1,0,0]
                        for r,x in product_rule(v,w):
                            a=B[i,*r]
                            A[j,a]-=c*x/2
                            A[a,j]-=c*x/2
def normals(ch):
    return [t for t,(i,a,b,c) in enumerate(op.basis(ch,N)) if (a,b,c)==(1,0,0)]
def metric4(path,ch,data):
    assert data['h']==0 and data['th']==Q('7/20') and data['p']==Q('3/10') and data['t']==Q('7/10')
    assert all(0<k<1 for k in data['kappa'])
    M=arb_mat(840,840)
    assert len(data["kappa"])==3
    for i,s in enumerate(ch):
        X=mixblock(path,data['p'],data['t'],s)*ar(data['kappa'][i])
        assert X.nrows()==X.ncols()==280
        l=i*280
        for j in range(280):
            for k in range(280):M[l+j,l+k]=X[j,k]
    return M
def stage(M,ch,data,aux):
    H,C,C1=noise(ch)
    A=M-H*ar(Q(-1,3)**aux)
    if aux==0:
        lift(A,ch,data)
        eliminate(A,C)
    if aux==1:eliminate(A,C1)
    return A
def floating(A):
    a=np.array(A.tolist(),float)
    assert np.max(abs(a-a.T))<1e-7
    return (a+a.T)/2
def pay(A,ch,R):
    I=normals(ch)
    assert len(I)==len(R)
    for j,r in enumerate(I):
        assert len(R[j])==len(I)
        for k,s in enumerate(I):
            assert R[j][k]==R[k][j]
            A[r,s]+=ar(R[j][k])
def check(A):
    a=floating(A)
    # Numerical Cholesky nominates a dyadic square root of A - b I.
    # Prove A - LL^T positive definite by row diagonal dominance.
    eig=float(np.linalg.eigvalsh(a)[0])
    assert eig>0,eig
    L=np.linalg.cholesky(a-eig/3*np.eye(len(a)))
    L=arb_mat(L.tolist())
    D=A-L*L.transpose()
    margins=[]
    for i in range(len(a)):
        r=D[i,i]-sum(abs(D[i,j]) for j in range(len(a)) if j!=i)
        assert r>0,(i,r,eig)
        margins.append(lb(r))
    m=min(margins)
    return str(Q(m*10**16//1,10**16))
def global_R(charges):
    R=[[Q(0)for _ in range(6)]for _ in range(6)]
    for ch,cost in zip(op.CHARS,charges):
        I=[j for j,x in enumerate(ch) if x==1]
        for t,i in enumerate(I):
            for u,j in enumerate(I):
                r=cost[t][u]/2
                for a,ax in ((i,1),(5-i,ch[1 if i==0 else 0])):
                    for b,bx in ((j,1),(5-j,ch[1 if j==0 else 0])):
                        R[a][b]+=ax*bx*r
    return R
def rational(file):
    data=read(file)
    data['charges']=[[[Q(y) for y in row] for row in mat]for mat in data['charges']]
    data['kappa']=list(map(Q,data['kappa']))
    data['L']=[[[Q(y) for y in row] for row in mat]for mat in data['L']]
    for k in ['p','t','th','h']:data[k]=Q(data[k])
    return data
def run(file,path):
    auxset=[0,1,2,3]
    data=rational(file)
    assert len(data['charges'])==4
    margins={}
    start=time.monotonic()
    for ch,R in zip(op.CHARS,data['charges']):
        M=metric4(path,ch,data)
        for aux in auxset:
            A=stage(M,ch,data,aux)
            if not aux:pay(A,ch,R)
            eps=check(A)
            print(file,'χ',ch,'auxiliary',aux,'lower',eps,'elapsed',time.monotonic()-start,flush=True)
            margins[str((ch,aux))]=eps
    if margins:
        assert len(margins)==16 and min(map(Q,margins.values()))>0
        result=dict(name=data['name'],kappa=data['kappa'],R=global_R(data['charges']),lower=margins)
        Path(data['name']+'-result.json').write_text(json.dumps(result,default=str,indent=1)+'\n')

def verify_tail():
    pi=arb.pi()
    r=ar(1)/3
    s=ar(3)/5
    K=((1-2/pi)/3).exp()/(arb(3).sqrt()*(1-r*r).sqrt())
    A=(1+s*s)/(4*(1-s*s))-ar(3)/128
    B=s/(1-s*s)
    assert A>B/2
    L=1/(2*K*(1-s*s)*(A+(A*A-B*B/4).sqrt()))
    bound=12*L*(r/s)**15/(ar(13)/20*ar(4)/5)
    assert bound<ar(11)/2000
    print('Tail before division by 7/10',bound)
if __name__=='__main__':
    ctx.prec=192
    verify_tail()
    for name in ['T700','T701','T702']:
        run(name+'.json','plane_extra.json')
    print('All 48 matrix tests passed.')
