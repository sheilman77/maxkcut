from tail import tail,psd_tail
from check import *
if not __debug__:raise RuntimeError()
psd_tail()
for k,el,b in [(9,'.715','.012'),(8,'.75','.012'),(7,'.79','.012'),(6,'.855','.012'),(5,'.95','.012')]:
 G=Gram(k-1,True)
 assert tail(k,el,b)<a('.001')
 print(k,el,b,evaluate(G,el,b,'.95',True,top='.999'),flush=True)
