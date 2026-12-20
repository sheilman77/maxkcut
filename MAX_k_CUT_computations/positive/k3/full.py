from run import *
verify_P()
ptr=4600
for row in [(4600,5300,100,80,8,8,4),(5300,6500,50,80,8,8,4),(6500,6780,40,80,8,8,4),(6780,7000,20,110,8,8,4),(7000,7280,20,110,10,16,4),(7280,7420,10,150,12,16,4),(7420,7500,10,190,12,16,4)]:
 a,b,d,*p=row
 assert a==ptr and a<b and d>0 and (b-a)%d==0
 ptr=b
 print('block',row,flush=True)
 for j in range(a,b,d):
    assert do(j,j+d,*p)
assert ptr==7500
