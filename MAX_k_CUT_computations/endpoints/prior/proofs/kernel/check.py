"""Run from the certificate folder. A path to ratios.csv can be specified."""
import json,sys,csv
from pathlib import Path
from verify import profile as classic
from verify2 import profile as refined
from verify3 import profile as transformed
if not __debug__:raise RuntimeError('Enable assertions')
def read(p):return list(csv.DictReader(open(p)))
def main():
    ratios=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../ratios/ratios.csv')
    lower={int(x['k']):x['lower'] for x in read(ratios)}
    for name,fun in [('basic',classic),('low',classic),('boot',refined),('shift',refined),('seed',refined),('nonlinear',refined),('quad',transformed),('rough',transformed),('bridge',transformed),('wide',transformed),('extra',transformed)]:
        for row in read(name+'.csv'):
            k=int(row['k'])
            pf=json.load(open(name+str(k)+'.json'))
            assert pf['k']==k and lower[k]==pf['ratio']
            if fun is transformed:
                assert (name in ('wide','extra'))==(pf.get('integration_variable')=='y')
                assert int(row['u'])==pf['curve'][5]
            if 'shift' in row and float(row['shift'])>0:
                assert row['tau']==pf['tau'] and row['shift']==pf['shift'] and float(row['shift'])>0
            output=fun(k,pf)
            assert list(map(str,output))==[row[b] for b in ['k','A','B','C','U','E']],(name,row,output)
            print('verified',name,*output,flush=True)
if __name__=='__main__':main()
