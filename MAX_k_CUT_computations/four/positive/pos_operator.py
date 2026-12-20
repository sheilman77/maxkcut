"""Local certificate for four balanced cells and positive correlations."""
from op_ext import *
from exact_pd import check
from pos_far import DP,MAX
from reduce_seg import prove
from pscore2 import generate

ctx.prec=256
seg=(0,24,0,30)
assert int(300*MAX)==seg[1]
paths[30]='plane_-30.json'
KAPPAS=[[Q(z,1000)for z in v]for v in ((880,880,880),(830,985,985),(900,900,900),(840,970,985))]
TAU=Q('.0001')
def tail_test():
    s=ar('3/5')
    K=((1-2/arb.pi())/3).exp()/arb(3).sqrt()
    A=(1+s*s)/(4*(1-s*s))-ar(3)/128
    B=s/(1-s*s)
    assert A>B/2
    L=1/(2*K*(1-s*s)*(A+(A*A-B*B/4).sqrt()))
    v=4*L*ar(MAX)**7/s**8/(ar('7/10')*ar('13/20')*ar('4/5'))
    assert v<ar(TAU)
    print('Positive active tail',v.str(12),flush=True)

def sub(A,I,J):
    return arb_mat([[A[i,j]for j in J]for i in I])

def compression(M,s):
    B=[t for t in op.keys(N)if (-1)**(t[0]+t[2]+1)==s]
    I=[j for j,t in enumerate(B)if sum(t)<=7]
    J=[j for j,t in enumerate(B)if sum(t)>7]
    assert len(I)==60 and len(J)==220
    T=sub(M,J,I)
    C=sub(M,J,J)
    assert Q(check(C))>0
    return sub(M,I,I)-T.transpose()*C.inv()*T

def mdense(ms,ch,k):
    A=arb_mat(180,180)
    for i,(s,t)in enumerate(zip(ch,k,strict=True)):
        B=ms[s]*ar(t)
        for j in range(60):
            for k1 in range(60): A[i*60+j,i*60+k1]=B[j,k1]
    return A

def input_data(ch):
    basis=op.basis(ch,N)
    I=[j for j,t in enumerate(basis)if sum(t[1:])<=7]
    assert [basis[j]for j in I]==op.basis(ch,7)
    T,C,C1=noise(ch)
    convert=lambda c:{I.index(i):v for i,v in c.items()}
    data=rational('T700.json')
    assert data['deg']==3
    S=arb_mat(840,840)
    lift(S,ch,data)
    nrm=[I.index(i)for i in normals(ch)]
    return sub(T,I,I),convert(C),convert(C1),sub(S,I,I)*ar('1/2'),nrm

def posnoise(T,ch,n,x):
    g=arb_mat(180,180)
    blocks=[[] for _ in range(8)]
    for j,(_,a,b,c)in enumerate(op.basis(ch,7)):
        blocks[a+b+c].append(j)
    for d,J in enumerate(blocks):
        if n==d==0:continue  # balanced
        z=ar((-1)**(d+1)*Q(1,3)**n*x**(d+n-1))
        for i in J:
            for j in J:g[i,j]=T[i,j]*z
    return g

def charge(A,I):
    J=np.delete(np.arange(A.nrows()),I)
    z=floating(A)
    T=z[np.ix_(J,I)]
    R=T.T@sla.solve(z[np.ix_(J,J)],T,assume_a='pos')-z[np.ix_(I,I)]
    R=(R+R.T)/2+.001*np.eye(len(I))
    R=[[Q(round(v*10**7),10**7)for v in row]for row in R]
    for i,r in enumerate(I):
        for j,t in enumerate(I):
            assert R[i][j]==R[j][i]
            A[r,t]+=ar(R[i][j])
    return R

def posprices(kappa,R):
    d=[1-x-TAU for x in kappa]
    assert min(d)>0
    a=[max(R[i][i],R[5-i][5-i])for i in range(3)]
    b=[max(Q(0),R[i][5-i])for i in range(3)]
    c=[max(R[j][k]for j in [x,5-x]for k in [y,5-y])for x,y in [(0,1),(0,2),(1,2)]]
    assert all(ai>=bi>=0 for ai,bi in zip(a,b))
    return d,a,b,c

def verify_positive():
    start=time.monotonic()
    tail_test()
    generate(MAX,'score-positive.out')
    ctx.prec=256
    assert raw_data(paths[30])['percent']=='-30'
    m={s:[compression(M,s)for M in metrics(seg,s)]for s in [-1,1]}
    print('Plane and compressed forms',round(time.monotonic()-start,2),flush=True)
    margins=[]
    charges=[[[None]*4 for k in KAPPAS]for y in [0,1]]
    for ci,ch in enumerate(op.CHARS):
        T,C,C1,V,I=input_data(ch)
        for y in [0,1]:
            x=Q(seg[y],100)
            ms={s:v[y]for s,v in m.items()}
            H=posnoise(T,ch,0,x)
            for j,kap in enumerate(KAPPAS):
                A=mdense(ms,ch,kap)-H+V
                eliminate(A,C)
                eliminate(A,C1)
                charges[y][j][ci]=charge(A,I)
                margins.append(check(A))
            for n in [1,2]:
                A=mdense(ms,ch,[Q(83,100)]*3)-posnoise(T,ch,n,x)
                if n==1:eliminate(A,C1)
                margins.append(check(A))
            print('Character',ci,'side',y,'least through now',min(map(Q,margins)),'seconds',round(time.monotonic()-start,2),flush=True)
    assert len(margins)==48 and min(map(Q,margins))>0
    terms=[(j,[posprices(kap,global_R(charges[y][j]))for y in (0,1)])for j,kap in enumerate(KAPPAS)]
    assert prove(terms,DP,'score-positive.out')
    Path('positive-charges.json').write_text(json.dumps(dict(charges=charges,margins=margins),default=str,indent=2)+'\n')
    print('Four balanced positive local tests passed',round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':verify_positive()
