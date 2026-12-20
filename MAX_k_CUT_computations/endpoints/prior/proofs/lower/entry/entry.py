from verifyboot import *
import io
def make(k):
 v,z,xi=stages(k)
 inp=data[k]
 n,mu,F,m,*_=scores(k)
 b=dict(k=k,mu=upper(mu,12),m2=upper(m[2],12),v=upper(v,11),z=upper(z,11),xi=upper(xi,11))
 for dia in (20,27,30,34,40,50,0):
  rows=inp[2 if dia<=34 else 1]
  x0,_,a1,*_=rows[0]
  assert dataV(x0)<2
  rad=dia or 34
  beta=min([r[-1].lower()for r in rows if r[3]<100+rad and r[4]>100-rad])
  theta=n*a1/(k*mu*R(k).sqrt())
  err=2/mu*Q(-x0)**k*(1/(k*phi(x0))+a1+1)+R('1e-20')
  cap=str(dia) if dia else ''
  b.update({'beta'+cap:-upper(-beta,9),'theta'+cap:upper(theta,12),'err'+cap:upper(err,15)})
 for j,name in enumerate(['rough' if k==11 else 'bridge','quad']):
  row=next(r for r in csv.DictReader(open(''+name+'.csv')) if int(r['k'])==k)
  for key in 'ABCUE':b[key+str(j)]=row[key]
 with open(f'entry{k}.csv','w') as fl:
  wr=csv.DictWriter(fl,fieldnames=b.keys())
  wr.writeheader();wr.writerow(b)
if __name__=='__main__':
 for k in [11,10]:make(k)
