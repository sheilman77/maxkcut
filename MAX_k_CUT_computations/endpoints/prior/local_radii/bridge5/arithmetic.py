"""Verify directed bounds for the six transfer comparisons."""
from tables import *
from functools import lru_cache
from pathlib import Path
import subprocess
if not __debug__:raise RuntimeError("assertions required")
params=[
(18,7,8,0,39,.030,.310,.070,.525,.850,.980,-.008),
(20,8,10,0,39,.050,.310,.070,.525,.850,.980,-.008),
(24,9,12,0,39,.072,.320,.080,.530,.860,.960,.000),
(24,9,12,1,60,.080,.340,.070,.590,.980,1.10,-.009),
(26,10,14,1,62,.120,.305,.065,.590,.920,1.,.000),
(26,10,14,1,62,.160,.290,.130,.700,1.35,1.50,.180)]
data=Path(os.getenv('FIVETABLES','../cert'))
G=np.load(data/'certg5.npy')
z=np.load(data/'tmass5.npz')
W,R=z['w'],z['r']
assert G.shape==(800,400) and W.shape==(800,) and R.shape==(400,)
assert all(t.dtype==np.float64 and np.all(t>=0) for t in (G,W,R))
for t0 in (W,R):assert sum(map(Q,t0))<Q('1.0000001')
@lru_cache(None)
def dataset(Ny,Ns,Na):
 ctx.prec=128
 kappa=1./(pi/(2*Ny)).cos()/(pi/(4*Ns)).cos()
 vec=[]
 for i in range(Ny+1):
    y=pi*i/Ny
    for j in range(Ns+1):
        x=pi*j/(2*Ns)
        vec.append([dyad(kappa*u) if abs(u).upper()>a('1e-30') else 0.
             for u in [y.cos(),y.sin()*x.cos(),y.sin()*x.sin()]])
 angles=[]
 for j in range(Na):
   a0=pi*j/3/Na;b=pi*(j+1)/3/Na
   angles.append([dyad(v) for v in [(A(2)/3).sqrt()*a for a in [b.cos(),a0.cos(),(b.sin()-a0.sin())/(b-a0),(pi/3-a0).cos()]]+[(3*b).cos()/A(6).sqrt(),(3*a0).cos()/A(6).sqrt()]])
 return b''.join(t.tobytes()for t in [G,W,R,np.array(vec),np.array(angles)]),Q(up(kappa*kappa,50))
def execute(i):
 Ny,Ns,Na,m,b,q,*x=params[i]
 args=(Ny,Ns,Na,m,b,1,.68,q,*x,.28)
 packet=dataset(Ny,Ns,Na)[0]
 output=subprocess.check_output(['./bridge'],input=(' '.join(map(str,args))+'\n').encode()+packet).decode()
 assert output.endswith('END\n')
 Path(f'bound{i}.txt').write_text(output)
 print('integrated',i,flush=True)
if __name__=='__main__':
 for i in sys.argv[1:] or range(len(params)):execute(int(i))
