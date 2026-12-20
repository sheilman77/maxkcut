"""Deterministic quadrature for the simplex agreement probability.

Section 4 of "Asymptotic optimality of the standard simplex at negative
correlations" gives p_k = k E[F_rho(X, Y)**(k - 1)], where F_rho is the
bivariate normal CDF with the same correlation as the Gaussian pair (X, Y).
This module evaluates that integral, including very small probabilities.
It does not minimize over partitions. The estimates use floating point.
"""

import math
from numbers import Integral

import numpy as np
from scipy.special import ndtr, ndtri, roots_legendre


def _validate(k, rho):
    if isinstance(k, bool) or not isinstance(k, Integral) or k < 2:
        raise ValueError("k must be an integer of at least 2")
    if not -1.0 <= rho <= 0.0:
        raise ValueError("rho must belong to [-1, 0]")


def _phi(x):
    return np.exp(-0.5 * x**2) / math.sqrt(2 * math.pi)


def _interval(center, h):
    """Mass of [center-h, center+h] for nonnegative center and half-width."""
    # Reflect the interval to avoid subtracting two numbers close to one.
    mass = ndtr(h - center) - ndtr(-h - center)
    # For extremely small half-widths use the integrated Taylor series.
    narrow = h * (1 + center) < 1e-4
    return np.where(narrow, 2 * h * _phi(center) *
                    (1 + (center**2 - 1) * h**2 / 6), mass)


def _cutoff(k, rho, c):
    """A common upper endpoint for the three half-axis integrations."""
    # Geometric bound for small k near -1. When Z>=1 and |W|<=1
    # (probability > 0.1), a competing pair loses on Z'<=0, |W'-W|<=c.
    # This has probability >= c*phi(2) > 0.05*c since c<=1.
    geometric = math.log(k) + math.log(0.1) + (k - 1) * math.log(0.05 * c)
    # The reverse hypercontractive inequality in Section 2 applied to
    # the k equiprobable simplex cells gives p_k >= k**(1-2/(1+rho)).
    reverse = (1 - 2 / (1 + rho)) * math.log(k)
    lower_log = max(geometric, reverse)
    if lower_log < -690:
        raise ValueError("outside the supported double-precision range")
    # Removing either outer Gaussian tail costs <= 4*k*Q(L) in total.
    # Truncating the inner integral costs <= k*(k-1)*Q(L), by the Lipschitz
    # bound for t**(k-1) on [0,1]. Thus the relative tail loss is < exp(-39)
    # in exact arithmetic. This bound does not cover quadrature or rounding.
    return math.sqrt(2 * (2 * math.log(k) - lower_log + 40))


def _rule(left, right, order):
    nodes, weights = roots_legendre(order)
    scale = (right - left) / 2
    return left + scale * (nodes + 1), scale * weights


def _z_rule(k, a, limit, order):
    # F**(k-1) varies rapidly when both scores approach the 1-1/k quantile.
    # Put half the nodes in a shrinking window around the diagonal transition.
    x = -ndtri(1.0 / k)
    transition = x / a
    width = 1 / (a * (1 + x))
    lo, hi = transition - 6 * width, transition + 12 * width
    if k < 1000 or not (0 < lo < hi < limit):
        return _rule(0, limit, order)
    m = order // 4
    pieces = (_rule(0, lo, m), _rule(lo, hi, order - 2 * m), _rule(hi, limit, m))
    return tuple(np.concatenate(axis) for axis in zip(*pieces))


def agreement(k, rho, order=192):
    """Approximate p_k(rho) by Gauss-Legendre integration on three axes.

    Increase order to check convergence. The function rejects inputs for
    which the simple lower bounds leave too little double-precision range.
    Only the exact endpoints rho=-1 and rho=0 are special-cased.
    """
    _validate(k, rho)
    if not isinstance(order, Integral) or order < 8:
        raise ValueError("order must be an integer of at least 8")
    k, rho = int(k), float(rho)
    if rho == -1:
        return 0.0
    if rho == 0:
        return 1.0 / k

    # X=aZ+bW and Y=aZ-bW for independent standard normals Z,W.
    a, b = math.sqrt((1 + rho) / 2), math.sqrt((1 - rho) / 2)
    c = a / b
    limit = _cutoff(k, rho, c)
    nodes, weights = _rule(0, limit, order)
    z_nodes, z_weights = _z_rule(k, a, limit, order)
    z, w, u = z_nodes[:, None], nodes[None, :], nodes[None, :]

    # At Z=-z, W=w with z,w>=0, a competing pair loses on
    # Z' <= -z and |W'-w| <= c*(-z-Z'). Integrate first in u=-z-Z'.
    # The product below evaluates F(-az+bw, -az-bw) on the whole grid.
    f_minus = (_phi(z + u) * weights) @ _interval(nodes[:, None], c * u).T

    # At Z=z use inclusion-exclusion, symmetry and exchangeability.
    # F(az+bw,az-bw) = Phi(az+bw) - Phi(-az+bw) + f_minus.
    # For large k the CDF may round to 1. Compute its complement directly
    # there and use log1p before multiplying the logarithm by k-1.
    f_plus = _interval(b * w, a * z) + f_minus
    upper = f_plus > 0.5
    complement = ndtr(-a * z - b * w) + ndtr(-a * z + b * w) - f_minus
    if np.any(complement[upper] < 0) or np.any(complement[upper] >= 1):
        raise ArithmeticError("unresolved bivariate tail, increase order")
    exponent = float(k - 1)
    power = np.empty_like(f_plus)
    power[~upper] = f_plus[~upper] ** exponent
    power[upper] = np.exp(exponent * np.log1p(-complement[upper]))
    power += f_minus ** exponent

    # Both signs of Z have been included. The two signs of W agree.
    z_mass = z_weights * _phi(z_nodes)
    w_mass = weights * _phi(nodes)
    return float(2.0 * k * (z_mass @ power @ w_mass))


def leading_term(k, rho):
    """Leading large-k equivalent in Theorem 1.1 at a fixed correlation."""
    _validate(k, rho)
    if rho == -1:
        raise ValueError("the large-k formula excludes rho=-1")
    a = 1 / (1 + rho)
    log_k = math.log(k)
    return math.exp(2 * math.lgamma(a) + (a - 1) * math.log(4 * math.pi * log_k)
                    - 0.5 * math.log1p(-rho * rho) + (1 - 2 * a) * log_k)


def rows():
    """Compare two orders, with the large-k equivalent only in its own sweep."""
    cases = [(k, rho) for k in (4, 5) for rho in
             (-1 / (k - 1), -0.5, -0.9, -0.99, -0.9999, -0.999999)]
    cases.extend((10**j, -0.5) for j in (2, 3, 4, 6, 8, 12, 16, 20))
    data = []
    for k, rho in cases:
        coarse = agreement(k, rho, order=144)
        fine = agreement(k, rho, order=288)
        leading = leading_term(k, rho) if k >= 100 else None
        data.append({
            "k": k,
            "rho": rho,
            "p_order_144": coarse,
            "p_order_288": fine,
            "relative_change": abs(coarse - fine) / fine,
            "large_k_leading_term": leading if leading is not None else "",
            "p_over_leading": fine / leading if leading is not None else "",
        })
    return data
