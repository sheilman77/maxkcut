# Gaussian simplex experiments at negative correlations

These are numerical checks written to accompany the December 19, 2026 analytic drafts. All three experiments use double precision. Their scope is restricted to the specified partitions, perturbations and quadrature rules.

From this directory, in an active Python 3.12 environment, run

~~~bash
python -m pip install -r requirements.txt
python -B reproduce.py --output ../results
~~~

This runs 13 unit tests, compares three numerical tables with the [reference CSVs](expected), and writes fresh CSVs to the chosen directory. Omit the output option for a read-only check. With the companion MAX-k-CUT folder present, it also compares $1-p_k(-1/(k-1))$ to the 48 saved lower endpoints. The comparison tolerance is $10^{-10}$ in absolute value. Use the main supplement to check the much narrower enclosures.

## Finite-label experiments

*Negative Gaussian noise stability near the regular tetrahedron*, Sections 2 and 3.1.

### Facet operator

[facets.py](facets.py) discretizes all six facets using product Gauss–Legendre quadrature. The two free gaps on each facet run from zero to the indicated cutoff. The variable `rho` is negative. Conjugation by the square root of the product of the quadrature weights and the row function $D$ makes $L=D^{-1}T$ symmetric. The intrinsic normalized second variation has operator $L-\rho I$.

[facets.csv](expected/facets.csv) lists the smallest and largest eigenvalues of the matrix for $L$. The fourth eigenvalue minus $\rho$ estimates the first eigenvalue of the normalized second variation after the three rotation modes. The two residuals are operator norms on orthonormal bases of rotation and offset fields. The expected eigenvalues of $L$ on these subspaces are $\rho$ and $1$, respectively. Two different boxes and orders give an empirical convergence check. The test suite compares the sparse eigensolver with a dense diagonalization on a smaller grid.

### Transferring mass from cell 1 to cell 2

[transfer.py](transfer.py) tests thin layers around the ray $(1,1,-2,0,\ldots)/\sqrt{6}$, using $k=4,5$. In the coordinates of the draft, $s$ is distance along that ray and $t$ is distance normal to the common face. The transverse coordinate lies in the unit interval $[-1,1]$ for four cells and an inscribed square for five. At $\rho=-2/\sqrt{7}$ the layer has $4\le s\le R$ and $0<t\le \exp((s^2-R^2)/2)/R$. At $\rho=-0.85$ it has $R\le s\le R+1/R$ and $0<t\le1/s$.

For a moved set $A$, the distance to the orbit equals $d=2\gamma(A)$. If $V_i(x)=\Pr(Y\in C_i\mid X=x)$, the exact energy change is

$$
\Delta=2\int_A (V_2-V_1)\,d\gamma+2\Pr(X\in A,Y\in A).
$$

The implementation integrates each term directly to preserve very small changes. In [transfer.csv](expected/transfer.csv) the quadratic term is stored as a base-10 logarithm because the probability can be below $10^{-400}$. The column `gap_over_d2` is $\Delta/d^2$. The column `gap_over_scale` divides the change by $d^2/\sqrt{\log(1/d)}$ at the transition, or by $d^{p_*}(\log(1/d))^{p_*-3/2}$ below it, where $p_*=(1-\rho^2/4)/(1-\rho^2)$. The $k=5$ experiment concerns the construction only. The lower bound in the finite-label note concerns four cells.

## Large-label experiments

*Asymptotic optimality of the standard simplex at negative correlations*, Theorem 1.1 and Section 4.

[agreement.py](agreement.py) computes $p_k(\rho)=k\,\mathbb E[F_\rho(X,Y)^{k-1}]$ for a bivariate Gaussian pair with joint distribution function $F_\rho$. Rotating to independent sum and difference coordinates reduces the CDF calculation to a one-dimensional quadrature. Small complementary probabilities are retained before raising the CDF to a high power. Two and three labels are tested separately using the exact angular formula and a planar angular integral.

[agreement.csv](expected/agreement.csv) compares orders 144 and 288. The last two columns are populated only for the large-label sweep at $\rho=-1/2$, where the proposed equivalent is $8\pi\log(k)/(\sqrt{3}\,k^3)$. The integral evaluates the regular partition. It does not compute an infimum over competitors.

## Reproducibility limits

[reproduce.py](reproduce.py) uses one BLAS thread. The eigensolver uses a fixed starting vector generated with seed 217. Its small residuals can vary with the linear algebra library. The comparison uses a relative tolerance of $10^{-8}$ for probabilities, distances, gaps and ordinary quantities. For differences between quadrature orders and small residuals it also allows absolute discrepancies of $10^{-9}$ and $10^{-12}$ respectively. The logged quadratic term uses an absolute tolerance of $10^{-8}$ in log units. These tolerances detect regressions. They are not rigorous quadrature error estimates or proofs of the analytic statements.
