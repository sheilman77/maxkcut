import finish as f
from finish import *
old=f.cell
def gen(s,e,v,lam,P):
 k=s.k;n=k-1;mu=s.mu
 a,b,c,u,d,L,gam,q=P[0]
 C=2*s.lam2*k/(n*n*mu**2)
 error=A('.121')*C*mu/(2*(A(k)/n).sqrt())
 out=[]
 for j in [3,2,A('2.5'),A('3.5')]:
   if not (v*k).sqrt()*j<A('.70'):continue
   for val,coef in [('1.16','.258')]:
    c1=c+error-C*(mu*j-A(coef)*j*j)
    u1=u-C*A(val)*mu*j/(2*A(k).sqrt())
    out.append((a-error,b,c1,u1,d+A('.00174'),L,gam,q))
 return P+out
def cell(s,H,v,lam,P,L,el,e,debug=False):
 return old(s,H,v,lam,gen(s,e,v,lam,P)if P[0][-1]==-1 and L>0 else P,L,el,e,debug)
f.cell=cell
