from grid import *
from bisect import bisect
import json
def p1(z):
 if z==1:return arb(0)
 z=a(z);return (z.acos()-z*(1-z*z).sqrt())/pi
def pairdata(level,H):
 H=[arb(x)/(da*dp) for x in H]
 points=[];weights=[];chord=[]
 start=0;f1=arb(0)
 for i,(l,h) in enumerate(mesh(False,level)):
    j=i*(D+1)
    if l<Q(415,1000): continue
    if not start:
        start=H[j];assert start>0
    for k in range(D+1):
        if l==Q(415,1000) and k==0:continue
        W=H[j+k]-H[j+k-1]
        assert W.lower()>-a('1e-20')
        u=Q(k,D+1)
        z=l+u*(h-l)
        points.append(z);weights.append(W)
        chord.extend([(l,W*a(1-u)),(h,W*a(u))])
        # convex single cap bound, refined with beta variance
        pp=p1(l)*a(1-u)+p1(h)*a(u)
        if h<1:
            xmax=a(h)
            pp=pp.min(p1(z)+a((h-l)**2*u*(1-u)/(D+2))*xmax/(pi*(1-xmax*xmax).sqrt()))
        f1+=W*pp
 W=[arb(0)];W2=[arb(0)];P=[arb(0)]
 for z,w in zip(points,weights):
    W.append(W[-1]+w); W2.append(W2[-1]+w*a(z*z));P.append(P[-1]+w*p1(z))
 F=lambda q:bisect(points,q)
 squares=[2*z*z-1 for z in points]
 def evalpair(q):
    assert -1<q<1
    i=bisect(squares,q);x=a(q)
    u=(1-x*x).sqrt()
    return P[i]+(W2[i]*u/(1+x)-W[i]*x.acos()/2)/pi,(W[i]/2-W2[i]/(1+x))/(pi*u)
 c0=Q(-1,4)
 F0,m=evalpair(c0)
 # Each pair function is convex on [-1,1]. For |rho+.25| <= .02 use
 # the curvature of the terms that are active on the whole interval.
 d=Q(1,50);u=a(c0)+arb(0,a(d))
 j=bisect(squares,c0-d)
 curv=(u*(1+u)*W[j]+2*(1-2*u)*W2[j])/((1+u)*(1-u*u).sqrt()**3*2*pi)
 # same lower bound with positive and negative parts separated
 curv=(a(c0-d)*a(1+c0-d)*W[j]+2*a(1-2*(c0+d))*W2[j])/(a(1+c0+d)*(1-a(c0+d)**2).sqrt()**3*2*pi)
 beta=curv/2
 values={}
 for lo in (-60,-65,-70,-75,-80,-85,-90,-95,-100):
    if lo==-60: panels=list(range(-600,-270))+list(range(-230,1000))
    else: panels=list(range(lo*10,lo*10+50))
    for k in panels:
        x=Q(2*k+1,2000);f,df=evalpair(x)
        for q in (Q(k,1000),Q(k+1,1000)):
            bq=(f-F0+df*a(q-x)-m*a(q-c0))/a((q-c0)**2)
            beta=beta.min(bq)
    values[str(lo)]=low(beta,10**10)
 # Expected triple excess at s, using a chord on each angular interval.
 pts=sorted(chord,key=lambda t:t[0])
 I=[x for x,w in pts]
 L=[[arb(0)] for _ in range(3)]
 for x,w in pts:
    for k in range(3):L[k].append(L[k][-1]+w*a(x**k))
 # Integral bound at s: (3/(2 pi)) * sum weight * (s-z)_+^2/(s sqrt(1-s^2)).
 T={}
 best=arb(0)
 for i in range(4150,8500):
    l=Q(i,10000);h=Q(i+1,10000);j=bisect(I,h)
    mass=L[0][j]*a(h*h)-2*L[1][j]*a(h)+L[2][j]
    val=3*mass/(2*pi*a(l)*(1-a(h*h)).sqrt()*a((9*l*l-3*Q(1,2))**2/4))
    best=best.max(val)
    if (i+1)%100==0:T[str((i+1)//100)]=up(best,10**10)
 ret=dict(F=up(start+5*f1-10*F0,10**10),m=low(m,10**10),pair=values,triple=T)
 return ret
def getrows(level):
 ctx.prec=100
 data={}
 with open('prices.txt') as f,open('scratch/out.txt') as g:
    rows=[]
    while s:=f.readline():
        A,C,L,N=map(int,s.split())
        row=[A,C,L]
        if L or A:
            H=list(map(int,g.readline().split()))
            assert len(H)==(D+1)*len(list(mesh(False,level)))
            if A not in data:
                info=pairdata(level,H);data[A]=info,H
                print('A',A,'F',info['F'],'m',info['m'],'P',info['pair'],'T(65)',info['triple']['65'],flush=True)
            assert H==data[A][1]
        row.append(int(g.readline()))
        arr=[]
        for i in range(N):
            X,u,w=map(int,f.readline().split())
            arr.append([X,u,w,int(g.readline())])
        rows.append([*row,arr])
    assert g.read().strip()==''
 ctx.prec=480
 return [rows,{a:b[0] for a,b in data.items()}]
if __name__=='__main__':
 level=array('q');level.frombytes(Path('scratch/shape').read_bytes())
 data=getrows(level[0])
 Path('scratch/data.json').write_text(json.dumps(data))
