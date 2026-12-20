# Local tetrahedral certificate cross-check

Run these additional scripts in the same directory as the four-set verification package after generating the moment tables and score output. Use the same Python packages, with assertions enabled and a single BLAS thread.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 independent_operator.py
python3 independent_gram.py
python3 independent_scalar.py
python3 independent_pd.py
```

The first script reconstructs the six oriented edges in the Cartesian frame from the four vertices. It transforms every input coefficient by multiplying three explicit linear forms and combining complementary edges. Equality of the resulting signed squares with the sparse rotation data is exact over the rationals. It then checks the noise matrices, polar rows, charge matrices and cubic corrections. The corrections use Gaussian monomial integrals to calculate every coefficient of the products with the normal coordinate and the degree-three test polynomials.

The second script converts the full plane and anchored normal monomial tables by explicit factorial formulas for the Hermite coefficients. It constructs the two full inverse Grams before adding the anchored contribution. The first two scripts compare individually enclosed real entries to a relative-plus-absolute tolerance of 1e-41.

The third script takes the pair charges directly from the four rational charge matrices. It obtains the envelope by intersecting lines, then proves the scalar comparison by splitting the sorted simplex into triangles along their longest sides. All arithmetic is rational.

The fourth script rebuilds the local inequalities directly using the Cartesian expansions, monomial tables and integrated cubic corrections, independently of the implementation of the noise, metric, correction, projection, and matrix positivity tests in the primary verification package. It shares the tables. It pays the normal charges before eliminating the polar rows and removes the pivot by explicit symmetric updates. It subtracts 1e-8 times the identity from each resulting matrix in the reduced coordinates. For this shifted matrix A a numerical inverse Cholesky factor nominates a dyadic matrix Q. The script verifies strict row diagonal dominance with positive diagonals of Q A Qᵀ using 192-bit balls. This implies Q is nonsingular and A is positive definite.

A further optional script, `universal_aux.py`, tests the auxiliary inequalities once at all three coefficients equal to 151/200. If preferred, these 12 tests imply all 36 auxiliary inequalities because each operator coefficient is at least 151/200 and the per-pair metrics are positive semidefinite. This optional simplification uses the primary verification routines.

## Analytic checks

- The correlation sign in the local identity gives the matrix weight −3(−1/3)^(d+n). The score along positive u is positive for negative correlation. Each flow has the same sign as u. Its normal displacement is √2 α times its first normal moment.
- The two one-dimensional capacities are applied to each fiber before averaging. The extra mass coefficient is paid from 0.7 times the normal Gaussian CDF increment in the second mixture component. Its remainder multiplies q² and is nonnegative. Both components of the mass term are already included in the mass table. Only normal degrees above zero require an extra factor 0.7 in the first cost.
- The folded plane density contains the reflection factor two and Jacobian 1/√2. The covariance tilt produces the three bivariate probabilities used in the integrator. Convexity of the log moment generating function gives the claimed upper tangent with quadratic coefficient 7/32. The Gaussian exterior correction has exponent −13/64 times the squared radius beyond 192.
- The factor 1/2 in the anchored Gram cancels reflection in the positive half-axis. Under the change of variables y = u²/2 the normal denominator has a common factor u. The remaining moment factor is (2y)^(m−1) for degree 2m. The normal table loads and plane table loads dominate their entrywise rounding errors in quadratic-form order.
- The covariance correction has nonnegative sum over characters for the actual edge moments. Subtracting it from the metric minus signed noise plus the normal charges yields a stronger sufficient inequality. On each individual character its sign is unrestricted.
- The conjugated two-dimensional Schur kernel and the incidence norm give 0.0054982882815608724 as an upper bound on the tail coefficient before division by 0.7. The first adverse omitted active degrees are 15 for even auxiliary degree and 14 for odd auxiliary degree.
- The scalar lower bound follows after multiplying the signed local gap by 2α²/D². The common score coefficient is bounded below by 0.470939.
