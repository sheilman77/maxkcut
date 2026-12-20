from s import *
from functools import cache
@cache
def mesh(hs,m,ls):
 h=R(hs);l=R(ls)/1000
 base=[-12,-4,-2,-1,0,l,h,5,8,12]
 def vals(a,b,count):
    Y=[]
    for j in range(count+1):
        x=a+(b-a)*R(j)/count
        Y.append((x,Q(x),phi(x)))
    for j,(x,q,p) in enumerate(Y[:-1]):
        y,r,u=Y[j+1];mass=q-r
        w=((p-u)-x*mass)/(y-x)
        yield x,y,mass-w,w
 out=[]
 for l,(a,b) in enumerate(zip(base,base[1:])):
    t=m if 3<=l<=6 else max(3,m//5)
    out.append(list(vals(a,b,round(float(b-a)*t))))
 return out
def integrate_joint(hs,coeff,s,lam,tau,n,m,ls):
 q=R(n-1)/2
 scale=q.sqrt()
 gamma=q.gamma()
 def endpoint(x,G,err):
    v=G[0]+G[1]*x+G[2]*(x*x-1)+G[3]*x*(x*x-3)+err
    b=2*lam*(1-tau*x)
    if not (b<0 or b>0):return v.max(0)+abs(b)
    r=q+v/b*scale
    if r<=0:return v.max(0)
    if not r>0:return v.max(0)+abs(b)
    p=r.gamma_upper(q)/gamma
    u=(q*r.log()-r).exp()/(gamma*scale)
    return v*((1-p) if b>0 else p)+abs(b)*u
 ss=R(0)
 for j,points in enumerate(mesh(hs,m,ls)):
    G=coeff[0 if j<4 else 1 if j==4 else 2 if j==5 else 3]
    for x,y,wx,wy in points:
        # difference from secant bounded by h^2/8 times negative second derivative
        err=(-(2*G[2]+6*G[3]*x).min(2*G[2]+6*G[3]*y)).max(0)*(y-x)**2/8
        ss+=wx*endpoint(x,G,err)+wy*endpoint(y,G,err)
 return ss
