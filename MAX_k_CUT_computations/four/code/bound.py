import numpy as np
from fields import *
import ctypes,sys
from math import comb
lib=ctypes.CDLL('./poly.so')
lib.integrate.argtypes=[ctypes.c_void_p]*2+[ctypes.c_int]*2
lib.integrate.restype=ctypes.c_double
def normal_integrals(l,h,d):
    l,h=a(l),a(h)
    lm=(-l*l/2).exp()/(2*pi).sqrt()
    hm=(-h*h/2).exp()/(2*pi).sqrt()
    t=( (l/arb(2).sqrt()).erfc()-(h/arb(2).sqrt()).erfc() )/2
    u=[t,lm-hm]
    for i in range(2,d+1):u.append(lm*l**(i-1)-hm*h**(i-1)+(i-1)*u[-2])
    return u
def segment(l,h,d):
    raw=normal_integrals(l,h,d)
    l,h=a(l),a(h)
    m=[sum(comb(i,j)*(-l)**(i-j)*raw[j] for j in range(i+1))/(h-l)**i for i in range(d+1)]
    for j in range(d+1):
        w=comb(d,j)*sum((-1)**k*comb(d-j,k)*m[j+k] for k in range(d-j+1))
        assert w>0
        p=[sum(comb(j,k)*comb(d-j,i-k)*h**k*l**(i-k) for k in range(i+1))/comb(d,i) for i in range(d+1)]
        yield [w*sum(x*y for x,y in zip(he(i),p)) for i in range(d+1)]
def rounded(v):
    u=float(v)
    assert abs(v-a(u))<a('1e-15')*abs(v)+a('1e-95')
    return u
@lru_cache(None)
def grid(d,m):
    pts=[Q(0)]
    while pts[-1]<11:
        z=pts[-1]
        nxt=Q(math.ceil(10**5*(z+(1+z*z/6)/m)),10**5)
        pts.append(min(Q(11),nxt))
    out=[]
    for l,h in zip(pts,pts[1:]):
        v=list(segment(l,h,d))
        if l>0:out[-1]=[x+y for x,y in zip(out[-1],v.pop(0))]
        out+=v
    out+=[[(-1)**i*z for i,z in enumerate(row)] for row in list(out)]
    assert abs(sum(row[0] for row in out)-1)<a('1e-25')
    assert all(abs(x)<a("1e20") for row in out for x in row)
    H=[sum(abs(row[i]) for row in out) for i in range(d+1)]
    V=np.zeros((d+1,128*((len(out)+127)//128)),dtype=np.float64)
    V[:,:len(out)]=np.array([[rounded(x) for x in row] for row in out]).T
    return V,H
def integrate(ps,eq,m):
    d=max(map(sum,ps));X,H=grid(d,m);n=X.shape[1]
    A=np.zeros((3,d+1,d+1,d+1),dtype=np.float64)
    E=arb(0)
    for t,r in ps.items():
        for j,z in enumerate(r):
            A[(j,)+t]=rounded(z)
            E+=abs(z)*math.prod(H[k] for k in t)
    assert n<=16384 and E<1000
    integral=lib.integrate(A.ctypes.data,X.ctypes.data,n,d)
    return a(integral)-eq+a('2e-8'),n,E
def verify():
    import compact_check as chk
    ctx.prec=400
    raw=json.loads(chk.DATA.read_text())
    chk.prepare(raw)
    fs=raw["fields"]
    seen={}
    for i,v in chk.epsilon.items():
        key=orbitkey(fs[i])
        assert key==chk.orbit(fs[i])
        if key in seen:
            assert seen[key]<=Q(v)
            continue
        m=8 if i in [j for j,_,_ in chk.EXTRA] else (14 if i in (0,9) else 10)
        ps,eq,_=combine(*parameters(fs[i]))
        assert max(abs(x) for r in ps.values() for x in r)<a('1e20')
        result,n,env=integrate(ps,eq,m)
        assert result<a(v), (i,result,v)
        seen[key]=Q(v)
        print('Family',i,'mesh',m,'n',n,'upper',result.str(13),'<',v,'envelope',env.str(5),flush=True)
    print('Verified all',len(seen),'polynomial orbits.')
if __name__=='__main__':
    verify()
