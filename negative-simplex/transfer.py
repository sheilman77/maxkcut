"""Numerical cost of the one-way transfers in the finite-k note, Section 3.1.

The mass is so small that subtracting two noise stabilities in binary64
would often return zero. Integrate the linear and quadratic terms directly.
The two thin layers used here need no sampling or random seed.
"""

import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ndtr

CRITICAL = -2.0 / math.sqrt(7.0)


def _phi(x):
    return np.exp(-0.5 * x * x) / math.sqrt(2.0 * math.pi)


def _rule(n, left, right):
    nodes, weights = leggauss(n)
    scale = 0.5 * (right - left)
    return left + scale * (nodes + 1.0), scale * weights


def _pair(x, y, rho):
    """Joint density of standard Gaussian coordinates of correlation rho."""
    sigma = math.sqrt((1.0 - rho) * (1.0 + rho))
    return _phi(x) * _phi((y - rho * x) / sigma) / sigma


def _difference(y, c):
    """phi(y-c) Phi(y+c) - phi(y+c) Phi(y-c), for c >= 0.

    Use the integrated Taylor series when the interval is short. In
    particular the critical layer can be much thinner than an ulp of y.
    For wider intervals use the small tail on either side of the origin.
    """
    u = np.abs(y)
    c2 = c * c
    small = 2.0 * c * _phi(y) * (
        1.0 + (y*y - 1.0) * c2 / 6.0
        + (y**4 - 6.0*y*y + 3.0) * c2**2 / 120.0
    )
    interval = np.where((1.0 + u)*c < 0.003, small, ndtr(c-u) - ndtr(-c-u))
    return _phi(y-c) * (interval - np.expm1(-2.0*y*c) * ndtr(y-c))


def _potential(s, t, z, wz, k, rho, order):
    """Integrate P(Y in C2 | X) - P(Y in C1 | X) over transverse z.

    Orthogonal coordinates are s(1,1,-2)/sqrt(6), t(1,-1)/sqrt(2),
    z1(1,1,1,-3)/sqrt(12) and, for k=5, z2(1,1,1,1,-4)/sqrt(20),
    with zero padding. Subtract the midpoint of conditional score means
    1 and 2 and divide the scores by sqrt(1-rho**2). The conditional
    scores can then be taken independent with variance 1, with respective
    means -c, c, b, d4, and (when present) d5.
    """
    beta = -rho / math.sqrt(1.0 - rho*rho)
    b = beta * math.sqrt(1.5) * s
    c = beta * t / math.sqrt(2.0)
    # The overlap of phi(y-c) and Phi(y-b) concentrates near b/2.
    v, wv = _rule(order, -11.0, 11.0)
    y = 0.5 * b[:, None] + v
    d4 = beta * (s[:, None] / math.sqrt(6) + 4*z / math.sqrt(12))
    others = ndtr(y[:, :, None] - d4[:, None, :])
    if k == 5:
        d5 = beta * (s[:, None, None]/math.sqrt(6)
                     + z[None, :, None]/math.sqrt(12) + 5*z/math.sqrt(20))
        others *= ndtr(y[:, :, None, None] - d5[:, None, :, :]) @ wz
    others = (others @ wz) * ndtr(y - b[:, None])
    return np.sum(_difference(y[:, :, None], c[:, None, :])
                  * (others * wv)[:, :, None], axis=1)


def transfer(k, rho, radius, order=32):
    """Return the cost of changing the whole layer from label 1 to 2.

    The parameter box is restricted to the range tested in binary64.
    For k=4 take |z| <= 1. For k=5 use an inscribed square.
    At the critical correlation the support starts at s0=4.
    """
    if k not in (4, 5) or not -0.92 <= rho <= CRITICAL:
        raise ValueError("use k=4 or 5 and -0.92 <= rho <= -2/sqrt(7)")
    if not 4.0 < radius <= 12.0 or not 16 <= order <= 64:
        raise ValueError("use 4 < radius <= 12 and 16 <= order <= 64")
    critical = rho == CRITICAL
    start, end = ((4.0, radius) if critical
                  else (radius, radius + 1.0/radius))
    s, ws = _rule(order, start, end)
    h = np.exp((s*s - radius*radius)/2) / radius if critical else 1.0/s
    v, wv = _rule(order//2, 0, 1)
    t = h[:, None] * v
    st_weights = ws[:, None] * h[:, None] * wv
    gaussian_weights = st_weights * _phi(s[:, None]) * _phi(t)
    bound = 1.0 / math.sqrt(k-3)
    z, wz = _rule(order, -bound, bound)
    z_weights = wz * _phi(z)
    distance = 2.0 * gaussian_weights.sum() * z_weights.sum()**(k-3)
    potential = _potential(s, t, z, z_weights, k, rho, 3*order)
    linear = 2.0 * np.sum(gaussian_weights * potential)

    # The second term is 2 P(X and Y in the layer). Coordinates separate
    # except that the permitted width in t depends on s.
    z_pair = wz @ _pair(z[:, None], z, rho) @ wz
    # The pair probability can be below 1e-400. Factor out the density
    # at (start, start) and retain the result in logarithmic units.
    variance = (1.0-rho)*(1.0+rho)
    log_corner = -math.log(2*math.pi*math.sqrt(variance)) - start**2/(1.0+rho)
    delta = s-start
    s_pair = np.exp(-start*(delta[:, None]+delta)/(1.0+rho)
                    -(delta[:, None]**2+delta**2-2*rho*delta[:, None]*delta)/(2*variance))
    t_pair = _pair(t[:, None, :, None], t[None, :, None, :], rho)
    st_pair = np.einsum("ia,jb,ij,ijab->", st_weights, st_weights, s_pair, t_pair)
    log_quadratic = log_corner + math.log(2.0 * st_pair * z_pair**(k-3))
    p = 2.0 if critical else (1.0-rho*rho/4.0)/(1.0-rho*rho)
    log_recip = -math.log(distance)
    log_scale = -p*log_recip + (-0.5 if critical else p-1.5)*math.log(log_recip)
    gap = linear + math.exp(log_quadratic)
    if not (0.0 < distance < 1.0 and linear > 0.0 and math.isfinite(log_quadratic)):
        raise ArithmeticError("invalid quadrature values")
    return dict(k=k, rho=rho, R=radius, order=order, p_star=p, distance=distance,
                linear=linear, log10_quadratic=log_quadratic/math.log(10), gap=gap,
                gap_over_d2=gap / distance**2,
                gap_over_scale=math.exp(math.log(gap)-log_scale))


def rows():
    """Test the two kinds of layers at several distances and two resolutions."""
    return [transfer(k, rho, radius, order)
            for k in (4, 5) for rho in (CRITICAL, -0.85)
            for radius in (6, 8, 10, 12) for order in (24, 36)]


if __name__ == "__main__":
    import csv
    import sys
    records = rows()
    writer = csv.DictWriter(sys.stdout, fieldnames=records[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
