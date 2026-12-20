"""Upper bounds valid for every integer k >= K in the first column.

Requires python-flint 0.9.0. Use Python with assertions enabled.
"""
from flint import arb, ctx
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Enable Python assertions")
ctx.prec = 160
sqrt2 = arb(2).sqrt()
phi0 = 1 / (2*arb.pi()).sqrt()
step = 1024
cut = 10
tail = arb("1e-16")


def phi(x):
    return phi0 * (-x*x/2).exp()


def cdf(x):
    return (-x/sqrt2).erfc()/2


def lam(x):
    return phi(x) / cdf(x)


def L(x):
    q = lam(x)
    return q * (x + q)


def endpoint(K):
    # Validate k-decreasing factors at the first possible integer K.
    k = arb(K)
    n = k-1
    a = 1 / (n*n-1).sqrt()
    M = arb("3.7") * k.log().sqrt()
    b = a*M
    assert b < arb("0.1")
    assert (a+1/n)*M*(k/n)*(2*k.log()).sqrt() < 1
    # The initial tail bound holds on [10, infinity).
    assert 4*(cut+1)**2*arb(".01").exp()*phi(cut-arb(".2")) < tail
    assert 1/lam(arb(0)) < 2
    # Accumulate the reverse maximum over the mesh.
    val = tail
    total = val * (1-cdf(arb(cut))**K)
    for j in range(cut*step-1,-1,-1):
        x = arb(j)/step
        y = arb(j+1)/step
        A = L(x-b/2)
        B = L(x-b)
        panel = A*(3*A+B)/(4*lam(y))
        val = val.max(panel)
        total += val * (cdf(y)**K-cdf(x)**K)
    total += val.max(arb(2)) / 2**K
    result = 3*(n*a)**3*total
    assert result.is_finite()
    return result


if __name__ == "__main__":
    targets = [
        (92,".485"), (100,".46"), (120,".405"), (150,".35"),
        (200,".285"), (300,".215"), (400,".175"), (500,".15"),
        (700,".117"), (1000,".09"), (2000,".054"), (5000,".027"),
        (10000,".0155"), (50000,".0042")
    ]
    results = []
    for K, cap in targets:
        val = endpoint(K)
        upper = int((val*10**9).upper().ceil().unique_fmpz())
        print(K, upper, cap, flush=True)
        assert val < arb(cap)
        results.append(dict(K=K, upper_times_billion=upper, cap=cap))
    Path(__file__).with_suffix('.json').write_text(json.dumps(results,indent=1)+'\n')
