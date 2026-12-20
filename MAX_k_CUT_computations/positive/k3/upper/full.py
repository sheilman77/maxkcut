from run import *
verify_P()
blocks=[(7500,7660,20,110,10,8),
        (7660,7800,20,140,10,9),
        (7800,7900,10,160,12,10),
        (7900,7960,10,190,14,11),
        (7960,8000,8,220,14,11)]
ptr=7500
ok=True
for row in blocks:
    a,b,d,*p=row
    assert a==ptr and a<b and d>0 and (b-a)%d==0
    print('block',row,flush=True)
    for j in range(a,b,d):
        if not do(j,j+d,*p,4,3,25):ok=False
    ptr=b
assert ptr==8000 and ok
