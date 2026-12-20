"""Run inside this directory, supplying the standard ratios CSV path."""
import csv,json,sys
from verify2 import profile as base
from verify3 import profile as shape
if not __debug__:raise RuntimeError('Enable assertions')
ratios={int(r['k']):r['lower'] for r in csv.DictReader(open(sys.argv[1]))}
for name in ['seed9','g3','o0','w18','w15']:
    pf=json.load(open(name+'.json'))
    assert pf['k']==9 and pf['ratio']==ratios[9]
    row,=list(csv.DictReader(open(name+'.csv')))
    if name=='seed9':result=base(9,pf)
    else:
        assert pf['integration_variable']=='y' and int(row['u'])==pf['curve'][5]
        assert row['tau']==pf['tau'] and row['shift']==pf['shift'] and float(row['shift'])>0
        result=shape(9,pf)
    assert list(map(str,result))==[row[key] for key in ['k','A','B','C','U','E']]
    print('verified',name,*result,flush=True)
