"""Uniform Fenchel penalties via a spatial cubature for each Bernstein control."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from reduce_ext import scaled
import subprocess

def estimate(g,z,out):
    assert 0<z<=1 and g in (32,64)
    inp=Path('score-grid-%d.in'%g).read_text().splitlines()
    head=inp[:3]
    N=35
    assert list(map(int,head[0].split()[:3]))==[N,7,g]
    co=[tuple(map(int,row.split())) for row in inp[3:]]
    assert len(co)==int(head[2])==2109
    charges={}
    for j in reversed(range(N+1)):
        def coeff(d):
            assert 1<=d<=N
            return (8*z**(d-1)*Q(comb(j,d-1),comb(N,d-1))+z**d*Q(comb(j,d),comb(N,d)))/9
        A=[(a,b,c,int(v*coeff(a+b+c)//1)) for a,b,c,v in co]
        assert sum(abs(v) for a,b,c,v in A)<2**82
        data='\n'.join(head+[' '.join(map(str,e))for e in A])+'\n'
        proc=subprocess.run(['./scoregrid'],input=data,text=True,capture_output=True,check=True)
        lines=proc.stdout.splitlines()
        assert len(lines)==81
        for h,line in enumerate(lines):
            i,k,m=map(int,line.split())
            assert h==i and k>0 and m>0
            if i in charges:
                old,o=charges[i]
                assert m==o
                k=max(k,old)
            charges[i]=(k,m)
        print('Score grid',g,'control',j,flush=True)
    assert set(charges)==set(range(81))
    Path(out).write_text(''.join('%d %d %d\n'%(d,v,m)for d,(v,m)in sorted(charges.items())))
    scaled(out)
    print('Simultaneous Fenchel bounds',out,flush=True)

if __name__=='__main__':
    estimate(32,Q(3,5),'score-low.out')
    estimate(64,Q(1),'score-all.out')
