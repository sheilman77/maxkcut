from fractions import Fraction as Q
from sys import argv
def prs(k,q,z=0,M=20,H=8,h=1,l=.9,tau=.68,sh=.68):
 return M,H,20,0,44,q,0,0,tau,l,h,z,sh,.28
def pxe(k,q,z=0,M=26,H=10):
 return M,H,18,0,44,q,(.214 if k==8 else .1875),.017,.58,.84,.96,z,.68,.28
k=abs(int(argv[1]))
end=int(argv[1])<0
assert 5<=k<=9 and (not end or k>=8)
extra=.000006
alist={5:(.01654,.36),6:(.01270,.36),7:(.0032,.072),8:(.0016,.050),9:(.001,.038)}
target,limit=alist[k]
if end:
 if k==8:params=[pxe(k,.022,-.006),pxe(k,.034),pxe(k,.046,.005)]
 else:params=[pxe(k,.020,-.004,28,11),pxe(k,.029,0,28,11),pxe(k,.038,.005,28,11)]
else:
 if k==9: params=[prs(k,.021,-.004),prs(k,.034,.001)]
 if k==8: params=[prs(k,.024,-.005),prs(k,.043,.001)]
 if k==7: params=[prs(k,.03,-.006),prs(k,.05,-.003),prs(k,.064,.007)]
 if k==6: params=[prs(k,.037,-.01),prs(k,.066,-.008),prs(k,.102,-.005),prs(k,.132,.01,24,9),prs(k,.167,.075,24,9),prs(k,.195,.16)]
 if k==5: params=[prs(k,.046,-.01),prs(k,.09,-.005),prs(k,.142,.002),prs(k,.178,.035),prs(k,.20,.115)]
if k<=6:params.append(prs(k,.20,.27,h=1.6,l=1.5,tau=1))
