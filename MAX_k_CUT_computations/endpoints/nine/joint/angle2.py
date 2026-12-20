from law import *
for k in (9,8):
 m=k-1
 F0,F=cdf(m)
 b=100
 vals=[F[min(N,isceil(m*j*j*N*N,(m-1)*b*b))]for j in range(b+1)]
 lower=[F0[min(N,isqrt((m*j*j*N*N)//((m-1)*b*b)))]for j in range(b+1)]
 mass=np.array([max(0,x-y) for x,y in zip(vals[1:],lower)],dtype=np.int64)
 print(k,mass.sum()/S)
 assert len(mass)==b and np.all((0<=mass)&(mass<=S))
 path='p%d.txt'%k
 np.savetxt(path,mass/S)
 assert np.array_equal(np.loadtxt(path)*S,mass)
