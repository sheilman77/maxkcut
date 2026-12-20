import verify_diagonal as vd
from flint import arb as A
vd.tab=vd.lookup()
for l,h in [(51,53),(60,62),(63,66),(86,90),(54,56),(57,59),(67,70),(71,75),(76,80),(81,85),(91,91)]:
    rows=list(__import__('csv').DictReader(open('slices.csv')))
    vd.mu=vd.box(A(rows[l-51]['mu'])-A('1e-10'),A(rows[h-51]['mu']))
    a='1.0' if l<=62 else '1.07'
    vd.one(l,h,a,lo=80,hi=120,mesh=150)
