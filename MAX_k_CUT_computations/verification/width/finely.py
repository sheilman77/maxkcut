"""At 192 bits, refine the mesh for the affected box and compare all coefficients."""
from pathlib import Path
import json
from fractions import Fraction as Q
import higher
def evaluate(h,d,npt,uk):
    key=('certified/d.05.json' if d=='.05' else f'refined/h{h}-d{d}.json')
    initial=json.loads(Path(key).read_text())
    assert initial['parameters']==[h,d,'1','12',str(npt),str(uk)]
    cert=higher.run(h,d,'1',12,2*npt,uk,d!='.05')
    Path(f'fine-{h}-{d}.json').write_text(json.dumps(cert,indent=2))
    least={t:Q(1000)for t in ('A','B','C','D','minus_mu_upper','shape')}
    for j,old in initial['coeffs'].items():
        vals={k:Q(cert[int(j)][k])-Q(v)for k,v in old.items()}
        vals['shape']=vals['A']+min(vals['B'],0)+min(vals['C'],0)
        for k,v in vals.items():least[k]=min(v,least[k])
    print('margins',h,d,{k:float(v)for k,v in least.items()},flush=True)
    assert least['shape']>=0 and least['D']>=0 and least['minus_mu_upper']>=0
    print('All 41 rows dominated on [0,1]',flush=True)
evaluate('.28','.13',5300,18)
evaluate('.30','.10',5300,18)
evaluate('.32','.05',6400,15)
