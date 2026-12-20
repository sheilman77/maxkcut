from make import *
import io,tempfile,subprocess,sys
checker=sys.argv[1]
@lru_cache(None)
def geometries(s,J):
 x=io.StringIO()
 geometry(s,J,x)
 return x.getvalue()
def do(a,b,M,k,s,J,sp=3,n=22,eps='.01',verbose=False):
 with tempfile.TemporaryFile("w+")as fp:
    fp.write(geometries(s,J))
    write_case(fp,A(a)/10000,A(b)/10000,M,A(eps),k,J,sp,n,s)
    fp.seek(0)
    r=subprocess.run([checker],stdin=fp,stdout=subprocess.PIPE,text=True)
    lines=r.stdout.strip().splitlines()
    assert len(lines)>=10,lines
    best=max(lines,key=lambda s:float(s.split()[-3]))
    print(a,b,M,k,s,J,'ok' if r.returncode==0 else 'FAIL',best,flush=True)
    if verbose:print(r.stdout)
    return r.returncode==0
