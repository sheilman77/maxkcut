import lines
from lines import a,poly,P,arb,F,phi
import struct,math
def add(f,x):
 l=math.nextafter(float(x.lower()),-math.inf); h=math.nextafter(float(x.upper()),math.inf)
 assert arb(l)<=x and arb(h)>=x and math.isfinite(l) and math.isfinite(h)
 f.write(struct.pack('dd',l,h))
def data(path):
 lines.init('line.json')
 lines.local()
 assert lines.cmax==F(87,20)
 assert all(2*x<a('2e-16') for x in P(a(9)))
 d=lines.den;u=lines.adj
 with open(path,'wb')as f:
    for i in range(-9*64,9*64+1):
        pp=P(a(i)/64)
        add(f,pp[0]);add(f,pp[1])
    for i in range(512):
        mid=a(87)*(2*i+1)/20480
        e=arb(0,a(87)/20480)
        T=poly([mid,arb(1)]);den=d(T);h=den(e)
        assert h>0
        for r in u:
          for q in r:
            q=q(T)
            num=q.derivative()*den-q*den.derivative()
            add(f,q[0]/den[0])
            add(f,num[0]/den[0]**2)
            add(f,(num.derivative()*den-2*num*den.derivative())(e)/h**3)
if __name__=='__main__':data('tables.bin')
