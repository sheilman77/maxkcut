"""Tetrahedral inverse-moment Gram upper bounds at a scaled correlation."""
import plane_verify as p
import sys
def generate(percent):
 r=p.ar(percent)/300
 sigma=(1-r*r).sqrt()
 theta=r*p.ar(8).sqrt()/sigma
 orig=p.scplane
 def function(t,z,n):
   q,u,v=orig(t*theta,z*theta,n)
   return q*p.ar(8).sqrt()/(3*sigma),u*theta,v*theta
 p.scplane=function
 p.extra_profiles=[(30,70)]
 p.profiles={ 'base':'7/20'}
 caps=p.capacities(128,False)
 M=p.calculate(caps,128,1)
 data=p.pack(M['base'],128,1,'7/20')
 data['percent']=str(percent)
 for j in ('raw_bins','mass_profiles'):
   data[j]={}
   for k,v in p.pack(M[j],128,1,'1/2').items():data[j][k]=v
 (p.HERE/('plane_%d.json'%percent)).write_text(p.json.dumps(data,indent=1)+'\n')
 p.scplane=orig
if __name__=='__main__':
 p.init(192)
 for arg in sys.argv[1:]:
   generate(int(arg))
