"""Gaussian helpers for the rescaling tests."""
from flint import arb as R, acb, ctx
import sys, csv
ctx.prec=128
sqrt2=R(2).sqrt()
sqrt6=R(6).sqrt()
norm=1/(2*R.pi()).sqrt()
def phi(z):return norm*(-z*z/2).exp()
def Q(z):return (z/sqrt2).erfc()/2
def sq(z):return z*z
def upper(z,places=8):
    assert z.is_finite()
    m=10**places
    n=int((z*m).upper().ceil().unique_fmpz())
    if places==12:assert z*m>n-1
    from decimal import Decimal
    assert Decimal(str(n/m))*m==n
    return n/m
