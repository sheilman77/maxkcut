from high import *
def floor(d,L=10**11):return int((L*d).lower().floor().unique_fmpz())-1
def ceil(d,L=10**11):return -floor(-d,L)
def down(x):return np.nextafter(x,0)
def table(k,rho):
 r=a(rho);rho=Q(rho);n=k-1;m=k-2
 c2,cs,C=priced(k,rho)
 alpha=tail.moments(k)[0]
 sig=(1-r*r).sqrt()
 s0=(1-a(1)/(n*n)).sqrt()
 t=n*r*s0/sig
 M=10**11
 assert 0<t<1
 ix=np.arange(300,-500,-1,dtype=np.int64)[:,None]
 im=np.arange(1,401,dtype=np.int64)[None,:]
 i=np.maximum(0,299+(np.where(ix<0,floor(t),ceil(t))*ix+M-1)//M)
 j=(ceil(t)*im-1)//M
 assert i.min()>=0 and i.max()<800 and j.min()>=0 and j.max()<400
 Z=np.load('../cert/certg%d.npy'%k)
 assert Z.shape==(800,400) and Z.dtype==np.float64
 U=down(floor((sig-C)*s0/sig)/M)
 V=down(floor(a(2).sqrt()*alpha)/M)
 assert a(U)<(sig-C)*s0/sig and a(V)<a(2).sqrt()*alpha
 G=np.minimum(V,down(U*Z[i,j]))
 assert G.min()>.01 and G.max()<1
 np.save('../cert/pos%d.npy'%k,G)
 D=[1300,975,616,397,274,196,136,99,69,46,33][k-5]
 trace=tail.trace(k,a(D)/1000000)
 c=Q(ceil(trace/(1-C),10**6),10**6)
 assert a(c)*(1-C)>trace and (1-a(c))*(1-C)>a('.50')
 Z=down(down(float((1-c)*Q(25,24)))*G)
 np.save('../cert/small%d.npy'%k,Z)
 print(k,float(rho),float(c),*[round(float(z),10)for z in [c2,cs,C,G.min(),G.max()]],flush=True)
 with open('../cert/c%d.txt'%k,'w')as f:f.write(str(c)+' '+str(rho)+'\n')
if __name__=='__main__':
 for s in sys.argv[1:]:
   k,rho=s.split(':')
   table(int(k),Q(rho))
