"""Diagnostic tests for Section 2 of the finite-k note."""

import unittest

import numpy as np

from facets import diagnose, discretize


class FacetTests(unittest.TestCase):
    def test_symmetric_conjugation_and_offsets(self):
        matrix, rotations, offsets = discretize(-0.5, 7, 6)
        self.assertEqual(matrix.shape, (6 * 7**2,) * 2)
        np.testing.assert_allclose(matrix, matrix.T, atol=1e-14, rtol=0)
        np.testing.assert_allclose(matrix @ offsets, offsets, atol=1e-14, rtol=0)
        combined = np.column_stack((rotations, offsets))
        np.testing.assert_allclose(combined.T @ combined, np.eye(6), atol=1e-13)

    def test_lanczos_against_full_diagonalization(self):
        # Check that the first three eigenvalues are all counted, even
        # though their multiplicity is exactly three by symmetry.
        rho = -0.5
        matrix, _, _ = discretize(rho, 9, 7)
        spectrum = np.linalg.eigvalsh(matrix)
        result = diagnose(rho, 9, 7)
        self.assertLess(spectrum[2] - spectrum[0], 1e-12)
        self.assertAlmostEqual(spectrum[0], result["lambda_min"], places=11)
        self.assertAlmostEqual(spectrum[-1], result["lambda_max"], places=11)
        self.assertAlmostEqual(spectrum[3] - rho, result["fourth_minus_rho"], places=11)

    def test_convergence_near_minus_one(self):
        # These tolerances test the implementation at two chosen settings.
        # They are not interval bounds on the continuous operator.
        rho = -0.99
        coarse = diagnose(rho, 14, 8)
        fine = diagnose(rho, 18, 10)
        self.assertLess(fine["rotation_residual"], 1e-8)
        self.assertLess(fine["rotation_residual"], coarse["rotation_residual"] / 100)
        self.assertLess(fine["offset_residual"], 1e-13)
        self.assertLess(abs(fine["lambda_min"] - rho), 1e-8)
        self.assertLess(abs(fine["lambda_max"] - 1), 1e-12)
        self.assertGreater(fine["fourth_minus_rho"], 0.65)
        self.assertLess(abs(fine["fourth_minus_rho"] - coarse["fourth_minus_rho"]), 2e-5)

    def test_parameter_domain(self):
        for args in ((-1, 10, 7), (0, 10, 7), (-0.5, 1, 7), (-0.5, 10, 0)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                discretize(*args)


if __name__ == "__main__":
    unittest.main()
