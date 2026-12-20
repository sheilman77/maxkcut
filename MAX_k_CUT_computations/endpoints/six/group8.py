"""Directed Gaussian assignment width bound from Hermite power series."""
from flint import arb, ctx, arb_mat
from fractions import Fraction as Q
from math import factorial as fac, comb, prod
from pathlib import Path
from functools import cache
import csv
import json, sys,time
ctx.prec=96
def a(x):
    if isinstance(x, arb): return x
    y=Q(x)
    return arb(y.numerator)/y.denominator
def ball(l,h):
    return ((l+h)/2)+arb(0,((h-l)/2).upper())
def part(n,m,p=1):
    if n==m==0:yield ()
    elif m>0 and n>=m*p:
        for i in range(p,n//m+1):
            for tail in part(n-i,m-1,i):yield tail+(i,)
def pairing(deg):
    d=sum(deg)//2
    co=[1]
    for x in deg:
        c=[fac(x)//(fac(x-2*r)*2**r*fac(r))*(-1)**r for r in range(x//2+1)]
        u=[0]*(len(c)+len(co)-1)
        for i,b in enumerate(co):
            for j,v in enumerate(c):u[i+j]+=v*b
        co=u
    return sum(v*(fac(2*(d-r))//(2**(d-r)*fac(d-r))) for r,v in enumerate(co))
sqrt2=arb(2).sqrt()
root=(2*arb.pi()).sqrt()
def phi(x):return (-x*x/2).exp()/root
def Phi(x):return (-x/sqrt2).erfc()/2
