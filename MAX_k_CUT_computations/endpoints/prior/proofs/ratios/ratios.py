"""Rigorous Frieze--Jerrum values for 4 through 51 colors.

Requires python-flint 0.9.0. Run python ratios.py > ratios.csv.
All reported numerical bounds use Arb and exact integer arithmetic.
"""
from math import isqrt
from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 152
pi = arb.pi()
sqrt2 = arb(2).sqrt()
sqrt2pi = (2 * pi).sqrt()
radius = 12
digits = 15


def rule(k):
    n = k - 1
    N = 1 + isqrt((5 * k * n - 1) // (2 * (k - 2)))
    assert 2 * N**2 * (k - 2) >= 5 * k * n
    degree = 0
    while n**(degree + 1) < 10**26:
        degree += 1
    return N, degree


def fj(k):
    assert 4 <= k <= 51
    n = k - 1
    N, degree = rule(k)
    r = arb(1) / n
    h = arb(1) / N
    var = 1 - r*r
    # Error of the infinite lattice and cost of deleting its tails.
    q = (-2 * pi**2 * N**2 * (1 - r) / k).exp()
    alias = 4 * q / (1 - q)**2
    sigma2 = 1 + r
    outside = 2 * sigma2 / radius * (-radius**2 / (2*sigma2)).exp()
    inside = h + (2*pi*sigma2).sqrt()
    pre = k / (2*pi*var.sqrt())
    loss = alias + 2*pre*outside*inside
    assert 0 < loss < arb("1e-19")
    # The CDF series after Hermite degree 'degree' has this error.
    tail = arb(0, arb(1) / (4 * n**(degree+1)))
    weights = []
    term = arb(1)
    for j in range(1, degree+1):
        term *= -r / j
        weights.append(term)
    rows = []
    for i in range(-radius*N, radius*N+1):
        x = i*h
        # col[j] = phi(x) He_j(x), 0 <= j < degree
        col = []
        a, b = arb(0), (-x*x/2).exp() / sqrt2pi
        for j in range(degree):
            col.append(b)
            a, b = b, x*b - j*a
        weighted = [c*w for c, w in zip(col, weights)]
        rows.append((i, (-x/sqrt2).erfc()/2, col, weighted))
    total = arb(0)
    decay = -1 / (2*n*N**2*var)
    # Symmetry reduces the work to one triangle.
    for l, (i, c, col, _) in enumerate(rows):
        for j, d, _, weighted in rows[:l+1]:
            cdf = c*d + sum(a*b for a,b in zip(col, weighted)) + tail
            exponent = decay * (n*(i*i + j*j) + 2*i*j)
            total += (1 if i == j else 2) * exponent.exp() * cdf**n
    ans = 1 - pre*h*h*total + arb(0, loss.upper())
    assert ans.is_finite() and ans.rad() < arb("1e-18")
    return ans


def decimal_ratio(a):
    assert 0 < a < 10**digits
    return "0." + str(a).zfill(digits)


def interval(k):
    N, degree = rule(k)
    a = fj(k)
    s = a * 10**digits
    lo = int(s.lower().floor().unique_fmpz())
    hi = int(s.upper().ceil().unique_fmpz())
    assert hi - lo == 1 and lo < s < hi
    return k, decimal_ratio(lo), decimal_ratio(hi), N, degree


if __name__ == "__main__":
    print("k,lower,upper,N,degree")
    for k in range(4,52):
        print(*interval(k), sep=",", flush=True)
