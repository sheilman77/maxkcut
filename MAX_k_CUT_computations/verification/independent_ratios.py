"""Direct Gauss-Legendre check of five ratios. See independent_ratios.md.
Run with python-flint 0.9.0 and Python assertions enabled.
"""
import csv
from pathlib import Path
from flint import arb, ctx
if not __debug__:
    raise RuntimeError('Enable assertions')
ctx.prec = 175
pi = arb.pi()
R, N, J, digits = 12, 260, 22, 28
invsqrt2 = 1/arb(2).sqrt()

def nodes(n):
    for i in range(n):
        yield arb.legendre_p_root(n, i, weight=True)

def gauss_error(deg, length, rho, maximum):
    return 4*length*maximum*rho**(1-2*deg)/(rho-1)

rows = []
for u, v in nodes(N):
    x = R*u
    rows.append((x, R*v, (-x*invsqrt2).erfc()/2))
inside = list(nodes(J))

def ratio(k):
    t = -arb(1)/(k-1)
    def factors(z):
        return (-1/(4*(1+z)), -1/(4*(1-z)), 1/(2*pi*(1-z*z).sqrt()))
    a, b, c = factors(t)
    kern = []
    for node, wt in inside:
        z = (node+1)*t/2
        e, f, g = factors(z)
        kern.append((e, f, g*t*wt/2))
    assert (-t)*(1+ (arb(8)+arb(1)/8)/2)/2 < arb(2)/3
    cdf_error = (-t)*gauss_error(J, 1, arb(8), arb(1))
    def errorball(bound):
        return arb(0, bound.upper())
    uncertainty = errorball(cdf_error)
    total = arb(0)
    for i,(x,v,px) in enumerate(rows):
        for j,(y,w,py) in enumerate(rows[:i+1]):
            h = (x+y)*(x+y)
            l = (x-y)*(x-y)
            cdf = px*py + sum(g*(e*h+f*l).exp() for e,f,g in kern) + uncertainty
            # In the far tails the enclosure for this probability can
            # contain zero. Use only interval products for the power.
            assert cdf.is_finite() and cdf.upper() >= 0 and cdf.lower() <= 1
            power = cdf
            for _ in range(k-2):
                power = power*cdf
            total += (1 if i==j else 2)*v*w*(a*h+b*l).exp()*power
    rho = arb(4)/3
    high = R*(rho-1/rho)/2
    bound = k*c*(k*high*high/(2*(1-t*t))).exp()
    truncation = 4*k*(-arb(R)**2/2).exp()/((2*pi).sqrt()*R)
    quadrature = 4*R*gauss_error(N, 2*R, rho, bound)
    val = 1-k*c*total+errorball(truncation+quadrature)
    assert val.is_finite() and val.rad() < arb('1e-30')
    return val

if __name__ == '__main__':
    ref = Path(__file__).resolve().parents[1]/'ratios.csv'
    with ref.open() as fp:
        rows15 = {int(r['k']):r for r in csv.DictReader(fp)}
    print('k,lower,upper')
    for k in range(5,10):
        val = ratio(k)
        assert arb(rows15[k]['lower']) < val < arb(rows15[k]['upper'])
        z = val*10**digits
        lo = int(z.lower().floor().unique_fmpz())
        hi = int(z.upper().ceil().unique_fmpz())
        assert hi-lo == 1 and lo < z < hi and 0 < lo < hi < 10**digits
        print(f'{k},0.{lo},0.{hi}',flush=True)

