import numpy as np, scipy.special as sp
from scipy.optimize import minimize_scalar
from math import sqrt,pi
import json,time
from fractions import Fraction as Q
a=1/sqrt(8);s=.6; theta=.35
def Phi2(x,y,n=16):
 x=np.asarray(x);y=np.asarray(y)
 S=sp.ndtr(x)*sp.ndtr(y);Th=np.arcsin(1/3)
 nodes,weights=sp.roots_legendre(n)
 for u,v in zip(nodes,weights):
  h=np.sin(.5*(u+1)*Th)
  S+=v*Th/(4*pi)*np.exp(-((x+y)**2/(1+h)+(x-y)**2/(1-h))/4)
 return S
def psi(w,z):
 c=a/sqrt(3)
 A=c*(z-sqrt(2)*w)
 B=c*(-z-sqrt(2)*w)
 return 6*a*(Phi2(A,B)+.5*(np.exp(-3*A*A/8)*Phi2(B-A/2,-A/2)+np.exp(-3*B*B/8)*Phi2(A-B/2,-B/2)))
N=40
nodes,weights=sp.roots_legendre(N)
def H(x):return sqrt(2)*sp.erf(x/4)
def c_mass(T):
 if T==0:return 1
 def f(v):
  g=(v+T)/2+(v-T)/2*nodes
  return (v-T)*(weights @ (H(g)*np.exp(-g*g/2)/sqrt(2*pi)))/(sp.ndtr(-T)-sp.ndtr(-v))**2
 return minimize_scalar(f,bounds=(T+.00001,T+12),method='bounded').fun
def b_pure(T):
 if T==0:return .8
 def f(v):
  return H(v)/(sp.ndtr((1-s)*v/.8)-sp.ndtr((T-s*v)/.8))
 return min(sqrt(2),minimize_scalar(f,bounds=(T+.00001,T+12),method='bounded').fun)
def leg(x,y,n):
 nodes,weights=sp.roots_legendre(n);return (x+y)/2+(y-x)/2*nodes,weights*(y-x)/2
def floatrun(grid=128):
 t=np.r_[0:3.00001:1/grid]
 b=np.array([b_pure(T) for T in t]); c=np.array([c_mass(T) for T in t])
 print(list(zip(t,b,c))[::grid//4])
 T,U=map(np.hstack,zip(*[leg(-18,0,80),*[leg(x,y,3)for x,y in zip(t,t[1:])],leg(3,18,80)]))
 Z,V=leg(0,13,80)
 idx=np.maximum(0,np.searchsorted(t,T,'right')-1);b=b[idx];c=c[idx]
 w=(Z[:,None]-T)/sqrt(2);z=np.broadcast_to(Z[:,None],w.shape)
 d=np.exp(-(w*w+z*z)/2)*V[:,None]*U/(sqrt(2)*pi)/psi(w,z)
 out={'mass_mixture':'7/20','pure_s':'3/5','degree':26}
 for key,h in [('mass',d/((1-theta)*b+theta*c)),('pure',d/((1-theta)*b))]:
  m={}
  P=h
  for i in range(27):
   M=P
   for j in range(0,27-i,2):
    m[f'{i},{j}']=str(float(M.sum()));M=M*z*z
   P=P*w
  out[key]=m
  print(key,[m[j]for j in ['0,0','1,0','0,2','2,0']])
 json.dump(out,open(f'plane_float{grid}.json','w'),indent=1)
if __name__=='__main__':floatrun()
