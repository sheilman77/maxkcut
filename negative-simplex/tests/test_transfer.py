"""Independent checks of the one-way transfer integrals."""
import math
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import erf, ndtr

from transfer import CRITICAL, _difference, _phi, _potential, transfer


class LayerTests(unittest.TestCase):
    def test_label_swap(self):
        y = np.linspace(-4, 4, 51)
        c = 0.15
        direct = _phi(y-c)*ndtr(y+c) - _phi(y+c)*ndtr(y-c)
        np.testing.assert_allclose(_difference(y, c), direct, atol=1e-16)
        # Limit as c tends to zero, below the floating-point spacing of y.
        derivative = 2*_phi(y)*(y*ndtr(y)+_phi(y))
        np.testing.assert_allclose(_difference(y, 1e-30)/1e-30, derivative,
                                   rtol=3e-13, atol=1e-20)

    def test_conditional_probabilities(self):
        # Independent calculation in raw score coordinates. A competitor's
        # score differences do not change on projecting to the hyperplane.
        for k in (4, 5):
            rho, s, t = -0.81, 4.1, 0.157
            x = np.zeros(k)
            x[:3] = np.array([1., 1., -2.])*s/math.sqrt(6)
            x[:2] += np.array([t, -t])/math.sqrt(2)
            means = rho*x/math.sqrt(1-rho*rho)

            def win(i):
                others = np.delete(means, i)
                return quad(lambda y: _phi(y-means[i])*np.prod(ndtr(y-others)),
                            -16, 16, epsabs=1e-18)[0]

            got = _potential(np.array([s]), np.array([[t]]),
                             np.array([0.0]), np.array([1.0]), k, rho, 128)[0, 0]
            self.assertAlmostEqual(got/(win(1)-win(0)), 1.0, places=10)

    def test_mass_and_underflow(self):
        for k in (4, 5):
            # The factor 2 in the L1 distance cancels the half-normal CDF factor.
            reference = erf(1/math.sqrt(2*(k-3)))**(k-3)*quad(
                lambda s: _phi(s)*erf(1/(math.sqrt(2)*s)), 12, 12+1/12,
                epsabs=1e-50)[0]
            data = transfer(k, -0.85, 12)
            self.assertAlmostEqual(data["distance"]/reference, 1, places=11)
            self.assertLess(data["log10_quadratic"], -400)
            self.assertGreater(data["gap"], 0)

    def test_refinement_and_decreasing_normalized_cost(self):
        for k in (4, 5):
            for rho in (CRITICAL, -0.85):
                coarse = transfer(k, rho, 12, 24)
                fine = transfer(k, rho, 12, 36)
                closer = transfer(k, rho, 6, 36)
                self.assertLess(abs(coarse["gap"]/fine["gap"] - 1), 1e-6)
                self.assertLess(abs(coarse["log10_quadratic"]-fine["log10_quadratic"]), 1e-6)
                self.assertGreater(closer["gap_over_d2"], fine["gap_over_d2"])


if __name__ == "__main__":
    unittest.main()
