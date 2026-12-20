from bparams import *
import bound as b
import time
def compute():
 raw=json.loads(DATA.read_text())
 prepare(raw)
 fs=raw['fields']
 target={}
 for i,v in epsilon.items():
    key=orbit(fs[i])
    assert key==b.orbitkey(fs[i])
    if key in target:
        assert target[key]<=Q(v)
        continue
    target[key]=Q(v)
    for j in range(1,N):
        B,u,m=params_at(j)
        ps,eq,_=b.combine(*scale_fields(params(fs[i]),B))
        assert max(abs(x) for r in ps.values() for x in r)<a('1e20')
        d=max(map(sum,ps))
        mesh=(122 if i in (0,17) else 80)//d
        start=time.monotonic()
        result,n,env=b.integrate(ps,eq,mesh)
        k=int((result*10**8).upper().ceil().unique_fmpz())
        assert result<a(Q(k,10**8))
        print(i,j,k,d,mesh,n,round(float(env),5),round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':compute()
