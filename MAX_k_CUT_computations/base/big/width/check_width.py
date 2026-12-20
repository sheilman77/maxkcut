"""Validate the finite combinatorics and compare directed replay results."""
from fractions import Fraction
from pathlib import Path
from functools import lru_cache
import json
import sys
from width_cert import graphs, pairing

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

@lru_cache(None)
def rec(d):
    # Fix a distinguished half-edge at the first vertex. The paired
    # half-edge can be any at another vertex. Relabel after removal.
    if not d:
        return 1
    if d[0] > sum(d[1:]):
        return 0
    total = 0
    for i in range(1, len(d)):
        q = list(d)
        q[0] -= 1
        q[i] -= 1
        total += d[i] * rec(tuple(sorted((j for j in q if j), reverse=True)))
    return total

def partitions(n, cap):
    if n == 0:
        yield ()
        return
    for i in range(1, min(n,cap)+1):
        for tail in partitions(n-i,i):
            yield (i,)+tail

def check_graphs():
    total=0
    for j in range(1,13):
        got=[d for d,_ in graphs(j)]
        assert sorted(got)==sorted(partitions(2*j,j))
        for deg in got:
            assert rec(deg)==pairing(deg)>0
            total+=1
    print('Verified',total,'degree sequences and all pairing counts through order 12')

def check_records(replay):
    root=Path(__file__).resolve().parent
    count=0
    for directory,n in [('certified',1),('refined',2)]:
        stored=sorted((root/directory).glob('*.json'))
        assert len(stored)==n
        for path in stored:
            data=json.loads(path.read_text())
            assert set(data['coeffs'])==set(str(k) for k in range(51,92))
            if replay:
                rebuilt=json.loads((Path(replay)/directory/path.name).read_text())
                assert data['parameters']==rebuilt['parameters']
            for k,v in data['coeffs'].items():
                A,B,C,D,U=(Fraction(v[t]) for t in ('A','B','C','D','minus_mu_upper'))
                assert A>0 and B<0 and C>=0 and D>0 and U<0
                assert B*B>2*C*C and 2*A*A>B*B
                if replay:
                    # Check each lower coefficient separately.
                    for key,value in v.items():
                        assert Fraction(value)<=Fraction(rebuilt['coeffs'][k][key])
                count+=1
    print('Checked',count,'integer and box pairs')
    if replay:
        print('All included lower bounds verified against fresh directed replay')

if __name__=='__main__':
    check_graphs()
    check_records(*sys.argv[1:] or [None])
