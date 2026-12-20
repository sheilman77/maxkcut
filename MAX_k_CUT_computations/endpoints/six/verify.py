import finish as f
from finish import U
f.setup()
T=1270000000
assert f.calc(10600,0)<0
print('all Z above 1.0600 excluded',flush=True)
def prove(l,u):
 d=f.calc(l,u,False)
 if d<T:
   print(l,u,d,flush=True)
   return d
 assert u-l>1,(l,u,d)
 m=(l+u)//2
 return max(prove(l,m),prove(m,u))
E=[0,2500,4500,5500,6250,6750,7000,7250,7450,7600,7750,7900,8050,8200,8300,8400,8500,8600,8750,9000,9250,9500,9750,10000,10250,10400,10600]
m=max(prove(l,u) for l,u in zip(E,E[1:]))
assert m<T
print('all pass',m,flush=True)
