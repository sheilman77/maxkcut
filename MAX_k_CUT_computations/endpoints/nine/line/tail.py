from grams import *
import json
def tail(k,ell,b,dim=36,aa='6.75'):
 n=k-1;N=n-1
 def m(i):return R(math.prod(range(1,i,2)))
 def jterm(j):
    s=dim+2*j
    return m(s)+m(s+2)+(m(s+4)-2*m(s+2)+m(s))/2+(m(s+6)-6*m(s+4)+9*m(s+2))/6
 def radial(h):
    return math.prod((R(3+i).sqrt()+R(3+i+N-1).sqrt())**2 for i in range(h))
 def W(h):
    return sum(comb(h,l)*jterm(l)*radial(h-l) for l in range(h+1))
 coef=R(n)*(R(N)/(k*a(aa)**2))**(dim//2)
 base=a(ell)+a(b)*(N+6)
 value=W(6)/(base-a(b)*(2*k+39))
 for h in range(5,-1,-1):value=(W(h)+a(b)*value)/base
 return value*coef
if __name__=='__main__':
 for k,ell in [(10,'.715'),(11,'.69'),(12,'.665'),(13,'.645'),(14,'.64'),(15,'.64')]:
    print(k,[float(tail(k,ell,'.012',dim)) for dim in [28,32,36,40,46]])
def psd_tail():
 from flint import arb_poly as Poly,arb_mat
 from lines import det
 Q=json.load(open('line.json'))
 t=Poly([0,1])
 M=[[sum(a(v[i][j])*(t-a('1.65'))**l for l,v in enumerate(Q['Q']))for j in range(4)]for i in range(4)]
 T=a('6.75')
 for h in range(1,5):
    D=det([r[:h]for r in M[:h]])
    for m in range(650):
      assert D(Poly([a('6.1')+R(2*m+1)/2000,R(1)]))(R(0,R(1)/2000))>0
    for l in range(5):
       assert arb_mat([[M[i][j](Poly([T,T]))[l]+int(i==j)*comb(36,l) for j in range(h)]for i in range(h)]).det()>0
