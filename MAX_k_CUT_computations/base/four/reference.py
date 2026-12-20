from moments import *
from fractions import Fraction as Q
assert alph>a('.34312512')
assert (energy(2)/4).sqrt()/(2*alph)<a('.25')
U=sum((-a('1/3'))**j*energy(j) for j in range(41))
E=(1-sum(energy(j) for j in range(41)))*a('1/3')**41
print('reference',U,'error at most',E)
assert U-E>a('.1425121342513536502')
assert U+E<a('.1425121342513536503')
