from sys import argv
k=int(argv[1])
assert 5<=k<=6
target,limit={5:(.0105,.36),6:(.0069,.36)}[k]
def p(q,z=0,ny=24,ns=9,L=20,l=.74,h=.97,tau=.50,shape=.735,rate=.22):
 return ny,ns,L,0,44,q,0,0,tau,l,h,z,shape,rate
if k==6:
 params=[p(.034,-.008),p(.061,-.006),p(.094,-.002),p(.121,.010),p(.128,.159,l=1.20,h=1.50,tau=.488,shape=.768,rate=.21),p(.2,.27,l=1.4,h=1.6,tau=.90)]
if k==5:
 params=[p(.045,-.01),p(.083,-.006),p(.123,-.002),p(.156,.018),p(.15,.129,l=1.17,h=1.464,tau=.505,shape=.594,rate=.227),p(.2,.25,l=1.4,h=1.6,tau=.90)]
extra=.000006
