"""Tetrahedral inverse-moment Gram upper bounds at zero correlation."""
import plane_verify as p
def constant(t,z,n):
 return (-p.ar(1)/3).acos()/(p.pi*p.pi.sqrt())*p.sqrt2/p.phi0,p.ar(0),p.ar(0)
if __name__=='__main__':
 p.scplane=constant
 p.extra_profiles=[(30,70)]
 p.profiles={ 'base':'7/20'}
 caps=p.capacities(128,False)
 M=p.calculate(caps,128,1)
 data=p.pack(M['base'],128,1,'7/20')
 data['rho']='0'
 for j in ('raw_bins','mass_profiles'):
   data[j]={}
   for k,v in p.pack(M[j],128,1,'1/2').items():data[j][k]=v
 (p.HERE/'plane_zero.json').write_text(p.json.dumps(data,indent=1)+'\n')
