# A second computation of the cut ratios for five through nine labels

This check evaluates the Gaussian agreement integral in Chapters R and Q by Gauss–Legendre quadrature. It uses neither Poisson summation nor a Hermite expansion of the bivariate CDF. The file ratios28.csv gives enclosures of width $10^{-28}$. The proof concerns the value achieved by the regular assignment. Optimality uses the other arguments in this collection.

Run from the top of the extracted package with python-flint 0.9.0 and assertions enabled.

    python3 verification/independent_ratios.py > new.csv
    cmp new.csv verification/ratios28.csv

## Error bound for one quadrature

Let $Q_m$ be Gauss–Legendre quadrature with $m$ nodes on a real interval of length $L$. Suppose the integrand is analytic on and inside the image of the Bernstein ellipse of parameter $b>1$ under the affine map from $[-1,1]$ to that interval, with modulus at most $M$. Then
\[
 \left|\int g-Q_m(g)\right|
 \le E(m,L,b,M)=4LM b^{1-2m}/(b-1).
\]
Indeed composing with $(z+z^{-1})/2$ gives a Laurent series on $b^{-1}<|z|<b$. The coefficient of order $j\ge 0$ has magnitude at most $Mb^{-j}$ by Cauchy's formula. The negative coefficients equal the corresponding positive coefficients. Truncation at orders $\pm(2m-1)$ gives a polynomial in the interval variable whose uniform error is at most $2Mb^{1-2m}/(b-1)$. Use polynomial exactness and positivity of the weights, which sum to $L$.

## Evaluating the bivariate CDF

Put $t=-1/(k-1)$ and use $\Phi$ for the univariate CDF. For real $x,y$,
\[
 F_t(x,y)=\Phi(x)\Phi(y)+t\int_0^1 p_{ut}(x,y)\,du,\qquad
 p_z(x,y)=
 \frac{\exp[-(x+y)^2/(4(1+z))-(x-y)^2/(4(1-z))]}
      {2\pi\sqrt{1-z^2}} .
\]
This follows by differentiating the Gaussian density to get $\partial_z p_z=\partial_x\partial_y p_z$ and integrating over a lower rectangle for real $z$ between $t$ and zero. The square root uses its branch positive at zero. On the ellipse for $[0,1]$ with $b=8$, we have
\[
 |ut|\le |t|\left(\tfrac12+\tfrac{8+1/8}4\right)<2/3 .
\]
Both reciprocal factors $1/(1\pm ut)$ have positive real part. Thus $|p_{ut}(x,y)|\le 1$ throughout the ellipse. The program uses 22 nodes and adds the error $|t|E(22,1,8,1)$ to each CDF enclosure before raising to the power $k-1$.

## Evaluating the outer integral

The agreement probability is the integral of $g=k p_t F_t^{k-1}$ over the plane. Restrict to $[-R,R]^2$ with $R=12$. The omitted part is at most $4k\varphi(R)/R$ by the Gaussian tail bound and $F_t\le1$.

For fixed real $y$, analytically continue the CDF in $x$ by the absolutely convergent integral
\[
 F_t(x,y)=\int_{u,v\ge0} p_t(x-u,y-v)\,du\,dv.
\]
The convergence is locally uniform, by an integrable Gaussian majorant on compact sets. Taking absolute values inside yields
\[
 |F_t(x,y)|\le e^{(\Im x)^2/(2(1-t^2))}.
\]
The same factor bounds the density after division by $p_t(0,0)$. Interchange the two variables for the other integral. For the ellipse of parameter $b=4/3$ on $[-R,R]$, put $H=R(b-b^{-1})/2$. In either coordinate, with the other real, the bound needed is
\[
 M=k p_t(0,0)\exp\!\left(\frac{kH^2}{2(1-t^2)}\right).
\]
Using 260 nodes per coordinate gives total quadrature error at most $4R E(260,2R,4/3,M)$. Indeed split the product error into one integration error integrated in the other coordinate and one error averaged by the positive weights in the other coordinate. In both terms that other coordinate stays real.

## Numerical enclosures

The script uses Arb ball arithmetic at 175-bit working precision, with enclosed nodes and weights from the Legendre polynomial routine. Symmetry in $x,y$ allows using one triangle. The program enlarges the ball by the two outer errors, subtracts from one, checks containment in the corresponding 15-place interval, and requires both bounds to fall strictly inside the same decimal interval of length $10^{-28}$. The 15-place intervals are used only for the final comparison.

