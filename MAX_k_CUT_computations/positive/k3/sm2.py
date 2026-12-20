import spec
from spec import A,gram,l2,tail
def check(l,r):
    mid=(l+r)/2
    q=mid.union(l).union(r)
    G=gram(mid,False)[0]
    H=gram(q,True)[0]
    v=l2(G*G).sqrt()+l2(H)*(r-l)/2+tail(q,2*spec.N+1)*A(6)/5/A(2*spec.N+2).sqrt()
    if v<1:return 1,v.upper()
    assert r-l>A('.0000001'),(l,r,v)
    a,b=check(l,mid);c,d=check(mid,r)
    return a+c,b.max(d)
if __name__=='__main__':
 spec.N=23
 for i,j in [(50,100),(100,200),(200,300),(300,400),(400,440),(440,460)]:
    print(i,j,*check(A(i)/1000,A(j)/1000),flush=True)
