from small_rad import *
def decimal12(e):
    sign="-" if e<0 else ""
    whole,frac=divmod(abs(e),10**12)
    result=f"{sign}{whole}.{frac:012d}"
    assert F(result)==F(e,10**12)
    return result

def up(v):
    w=10**12
    e=int((v*w).upper().ceil().unique_fmpz())
    assert num(F(e,w)).upper()>=v.upper()
    return decimal12(e)
def down(v):
    w=10**12
    e=int((v*w).lower().floor().unique_fmpz())
    assert num(F(e,w)).lower()<=v.lower()
    return decimal12(e)
def row(k):
    q=profile(k)
    assert q['L']*q['eps']/(2*(k-1)*q['mu']*num('.05'))<2-q['tau']-q['eps']-num('.1')
    v=dict(k=k,mu_lo=down(q['mu']),mu_hi=up(q['mu']),nu_lo=down(q['nu']),nu_hi=up(q['nu']))
    for key in ('curve','x','eps','p','B','cl','c3','cd','A','C0','L'):
        v[key]=up(q[key]) if key!='L' else up(q[key]+num('1e-8'))
    for key in ('A','C0'):
        assert num(v[key])-num('1e-12') < q[key] < num(v[key])
    v['b']=down(q['b'])
    return v
if __name__=='__main__':
    from csv import DictReader, DictWriter
    import sys
    if '--build' in sys.argv:
        with open("small.csv","w") as f:
            out=DictWriter(f,fieldnames="k mu_lo mu_hi nu_lo nu_hi curve x eps p B cl c3 cd A C0 L b".split())
            out.writeheader()
            for k in [17,16]:
                out.writerow(row(k)); f.flush()
    else:
        with open("small.csv") as f:
            tab=list(DictReader(f))
        assert len(tab)==2
        for k,y in zip([17,16],tab):
            expected=row(k)
            assert int(y['k'])==k and all(y[t]==v for t,v in expected.items() if t!='k'), (k,y,expected)
            print(k,y['L'],y['A'],y['C0'],y['b'],flush=True)
