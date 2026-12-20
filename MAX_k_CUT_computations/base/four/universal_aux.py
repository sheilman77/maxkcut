"""Optional test reducing auxiliary matrix work to all characters at min κ."""
from certify import *
ctx.prec=192
def universal_aux(path='plane_extra.json'):
    ops=[rational(n+'.json') for n in ['T700','T701','T702']]
    tau=min(min(data['kappa']) for data in ops)
    assert tau==Q(151,200)
    ref=dict(ops[0],kappa=[tau]*3)
    for data in ops:
        assert all(data[k]==ref[k] for k in ['p','t','h','th'])
    for ch in op.CHARS:
        M=metric4(path,ch,ref)
        for aux in [1,2,3]:
            margin=check(stage(M,ch,ref,aux))
            print(ch,aux,margin,flush=True)
    print('Universal auxiliaries passed.')
if __name__=='__main__':universal_aux()
