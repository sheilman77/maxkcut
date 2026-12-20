from flint import arb,ctx
from math import factorial
import struct,sys
ctx.prec=96
a=arb
wr=[a(s) for s in '1 1.10 1.22 1.40 1.59 1.95'.split()]
def w(p):return wr[p] if p<=5 else wr[4+p%2]*16**((p-4)//2)
N=13
def mid(x):
 z=float(x)
 assert abs(x-a(z))<a('1e-15')*max(a(1),abs(x))
 return z
def up(x):
 z=max(float(x.upper())*(1+1e-13),1e-280);assert a(z)>x;return z
def dn(x):
 z=float(x.lower())*(1-1e-13);assert 0<a(z)<x;return z
def write(*v):out.write(struct.pack('<'+'d'*len(v),*v))
def table(J=160,H=20):
 pi=arb.pi()
 P=30
 sr=[a(p).sqrt() for p in range(40)]
 def row(j):
    y=a(j)/J
    herm=[a(1),y]
    for p in range(1,P+1):
      herm.append((y*herm[p]-sr[p]*herm[p-1])/sr[p+1])
    ym=max(a(0),a(abs(j)-1)/J); yp=a(abs(j)+1)/J;
    # Absolute, interval-valued Hermite via mean-value theorem
    mag=[a(1)]
    for p in range(1,len(herm)):mag.append(abs(herm[p])+sr[p]*mag[-1]/J)
    phi=lambda u:(-u*u/2).exp()/(2*pi).sqrt()
    # Derivative of H_p phi is -sqrt(p+1) H_{p+1} phi
    # Tail w^{-1} <= 1024 r^p. Use u=.5 Mehler.
    M=lambda u:(u*u/3).exp()/(a(3)/4).sqrt()
    Ctail=a(1024)/2**P
    E=sum((p+1)*mag[p+1]**2/w(p) for p in range(P))+Ctail*(P+1)*2*M(yp)
    K=sum(herm[p]**2/w(p) for p in range(P))+Ctail*M(y)
    V=[herm[p]/w(p).sqrt() for p in range(N)]
    norm=sum(v*v for v in V).sqrt()
    la=(a('.09930') if j>=0 else a('.09928'))
    # separate signs at j=0
    W=phi(yp)*(-yp*yp/30-la*a(j+1)/J).exp()
    write(*map(mid,V),*map(mid,[v/norm for v in V]),up(K),up(E.sqrt()*phi(ym)/J),up(phi(y)),dn(W))
 for j in range(-20*J,28*J+1):row(j)
 for j in range(H+1):
    z=a(j)*pi/H
    write(mid(z.cos()),mid(z.sin()))
 write(dn((pi/(2*H)).cos()**2))
 for j in range(8*J):
    g=a('.166')*(j+1)/J
    write(up(g.exp()))
if __name__=='__main__':
 J,H=map(int,sys.argv[1:])
 with open('htab.bin','wb') as out:table(J,H)
