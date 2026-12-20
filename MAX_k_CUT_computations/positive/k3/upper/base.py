from flint import arb as A,arb_mat,ctx
from math import comb,factorial
ctx.prec=168
if not __debug__:raise RuntimeError
pi=A.pi()
def cd(N):
 # unnormalized integral 2 \int_0^a (a-x)cos(2pi n x) dx
 H=[[],[]]
 for l,t in enumerate([2,3]):
    h=[A(1)/(t*t)]+[A(1-(1 if n%t==0 else (-1 if t==2 else A(-1)/2)))/(2*(pi*n)**2) for n in range(1,N+1)]
    H[l]=[sum(comb(j,k)*h[abs(2*k-j)] for k in range(j+1))/2**j for j in range(N+1)]
 return [8*p-9*q for p,q in zip(*H)],[9*q-4*p for p,q in zip(*H)]
def cpoly(x,c):
 t=c[-1]
 for v in c[-2::-1]:t=v+x*t
 return t
def moments(N,a):
 V=[(pi/(2*a)).sqrt(),1/a]
 for j in range(2,N+1):V.append(V[j-2]*(j-1)/a)
 return V
def tail(r,N):
 z=2*r/(1+r*r)
 return z**(N+1)/(1-z)*(1+(1+r*r).sqrt()*5/((A(2*N+2)).sqrt()*r))/(1+r*r)
