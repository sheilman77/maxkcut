from tail import tail,psd_tail
from check import *
if not __debug__:raise RuntimeError()
psd_tail()
for k,el,b in [(10,'.715','.012'),(11,'.69','.012'),(12,'.665','.012'),(13,'.645','.012'),(14,'.64','.012'),(15,'.64','.012')]:
 G=Gram(k-1,True)
 assert tail(k,el,b)<a('.001')
 print(k,el,b,evaluate(G,el,b,'.807' if k==10 else '.75',True,top='.999'),flush=True)
