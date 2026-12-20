"""Exact checks for the final transition from T to N and the rounded cutoffs."""
from fractions import Fraction as Q
from pathlib import Path
if not __debug__:raise RuntimeError("Enable assertions")
import csv
here=Path(__file__).resolve().parent
rows=list(csv.DictReader(open(here/'prior/proofs/ratios/ratios.csv')))
sums={int(r['k']):(Q(r['lower']),Q(r['upper'])) for r in rows}
for k in range(5,10):
    lo,hi=sums[k]
    assert hi-lo==Q(1,10**15)
    print(k,lo,hi)
assert sums[6][0]>Q('.89153415')
assert Q(1243720024,10**11)<Q('.01270')
alpha_hi=Q((here/'prior/local_radii/bridge7/support7.txt').read_text().split()[1])
assert 6*alpha_hi**2<Q('.30475')
a2=Q(5,6)*Q('.58')
# Lower bounds on sqrt(1-a) and sqrt(1+a/5) by double squaring.
from math import isqrt
def lower_sqrt(q,den=10**12):
    return Q(isqrt(q.numerator*den**2//q.denominator),den)
al=lower_sqrt(a2)
ah=al+Q(1,10**12)
assert 0<al<ah<1 and al**2<=a2<ah**2
R0=(lower_sqrt(1-ah)+5*lower_sqrt(1+al/5))/6
assert R0>Q('.98139')
assert Q('.30475')*Q('1.01155')*(1-Q('.98139')**2)<Q('.1067')**2<Q('.10735')**2
assert Q('.000227942')<Q('.000397') and Q('.000152375')<Q('.000274')
print("Final scalar transitions passed")
