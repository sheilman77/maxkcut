"""Independent anchors for the agreement integral and its normalization."""

import math
import unittest

from scipy.integrate import quad

from agreement import agreement, leading_term


def triangle_agreement(rho):
    """Check k=3 independently by integrating the angle in the plane.

    The angular difference has density (1-rho**2)/(2*pi) times
    the c-derivative of (pi/2+asin(c))/sqrt(1-c**2), c=rho*cos(theta).
    This follows by integrating the joint radial density over the
    positive quadrant. For an angle between 0 and 2*pi/3, the probability
    of staying in the same cone under a uniform rotation is linear.
    """
    sector = 2 * math.pi / 3

    def integrand(theta):
        c = rho * math.cos(theta)
        derivative = (1 / (1 - c*c)
                      + c * math.acos(-c) / (1 - c*c)**1.5)
        return (1 - theta / sector) * derivative

    value, _ = quad(integrand, 0, sector, epsabs=1e-13, epsrel=1e-13)
    return (1 - rho**2) * value / math.pi


class AgreementTests(unittest.TestCase):
    def test_binary(self):
        for rho in (-0.01, -0.5, -0.99, -0.9999999999):
            with self.subTest(rho=rho):
                expected = math.acos(-rho) / math.pi
                self.assertAlmostEqual(agreement(2, rho) / expected, 1, places=10)

    def test_planar(self):
        for rho in (-0.1, -0.5, -0.95):
            with self.subTest(rho=rho):
                self.assertAlmostEqual(agreement(3, rho), triangle_agreement(rho),
                                       places=11)

    def test_tetrahedron_and_five_cells(self):
        for k in (4, 5):
            self.assertEqual(agreement(k, 0), 1 / k)
            self.assertEqual(agreement(k, -1), 0)
            for rho in (-0.5, -0.999999):
                with self.subTest(k=k, rho=rho):
                    fine = agreement(k, rho, 160)
                    self.assertGreater(fine, 0)
                    self.assertLess(fine, 1 / k)
                    self.assertAlmostEqual(agreement(k, rho, 80) / fine, 1,
                                           places=9)

    def test_rare_event_and_leading_constant(self):
        k = 10**20
        expected = 8 * math.pi * math.log(k) / (math.sqrt(3) * k**3)
        self.assertAlmostEqual(leading_term(k, -0.5) / expected, 1, places=11)
        fine = agreement(k, -0.5, 320)
        self.assertAlmostEqual(agreement(k, -0.5, 160) / fine, 1, places=8)
        self.assertTrue(0.9 < fine / expected < 1.1)

    def test_input_checks(self):
        for k, rho in ((1, -0.5), (4.5, -0.5), (4, 0.01), (5, -1.1)):
            with self.assertRaises(ValueError):
                agreement(k, rho)
        with self.assertRaises(ValueError):
            leading_term(3, -1)
