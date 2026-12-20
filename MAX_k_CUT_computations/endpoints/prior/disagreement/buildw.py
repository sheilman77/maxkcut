from flint import arb as A,ctx,acb
import width,contextlib,sys
params=['-.90 .65 .95','-.55 .72 1.04','-.55 .70 1.11','-.30 .76 1.17','-.10 .82 1.22']
width.tab=width.lookup(1200)
for k in range(5,10):
 with open('w%d.txt'%k,'w') as stream,contextlib.redirect_stdout(stream):
    width.coarse(k,0,*params[k-5].split(),mesh=300,lo=0,hi=162,step=2)
 print('width',k,flush=True)
