import finish as f
from finish import *
old=f.cell
def gen(s,e,v,lam,P):
 k=s.k;n=k-1;mu=s.mu
 a,b,c,u,d,L,gam,q=P[0]
 C=2*s.lam2*k/(n*n*mu**2)
 error=A('.031')*C*mu/(2*(A(k)/n).sqrt())
 out=[]
 for j in [4,3,5]:
   if not (v*k).sqrt()*j<A('.70'):continue
   for val,coef in [('1.26','.20')]:
    c1=c+error-C*(mu*j-A(coef)*j*j)
    u1=u-C*A(val)*mu*j/(2*A(k).sqrt())
    out.append((a-error,b,c1,u1,A('.0008'),L,gam,q))
 return P+out
def cell(s,H,v,lam,P,L,el,e,debug=False):
 return old(s,H,v,lam,gen(s,e,v,lam,P)if P[0][-1]==-1 and L>0 else P,L,el,e,debug)
f.cell=cell
s=setup(11)
s.rows=[r for r in s.rows if r[-1] in ('f8','f10','f11','w10','w12','w13','w11')]
from gx import globalx
t=A('.345')
v=rescale(s,t,s.v)
v=globalx(11,t)
H,V,lam,P=phases(s,t,v,True)
m=ebound(s,V,lam)
assert cover(s,H,V,lam,P,A(0),A(0),m,debug=True,limit=16)
print('11 local passed',f.N)
