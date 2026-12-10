# Numerical exploration of the unrestricted affine threshold

A [subsequent interval certificate](verified-constants.md) encloses the unrestricted slope to width $10^{-40}$. The floating-point results below record the original experiment.

The optional solver [`capacity_threshold.py`](../scripts/capacity_threshold.py)
gives the floating-point estimate

$$
\boxed{b_{\ast}\approx0.37752462975,\qquad C_{\mathrm{opt}}\approx1.37752462975.}
$$

These are numerical estimates, with no certified error enclosure. The
rigorous result supplied by the separate integer-arithmetic certificates was

$$
1.3773\le C_{\mathrm{opt}}\le1.3777.
$$

The capacity characterization is established in
[`global-affine-constant.tex`](global-affine-constant.tex), and continuity,
strict monotonicity, the unique capacity-one crossing, and the improved
certified bracket are discussed in
[`capacity-threshold-pass.md`](capacity-threshold-pass.md). The computation
here estimates the location of that crossing. It does not settle the
arithmetic nature of the constant or whether the critical affine coefficient
is attained.

## Boundary integral equation

For a parametrization $z:[0,2\pi]\to\partial K_b$, write the equilibrium
measure as $d\mu=\rho(\theta)d\theta/(2\pi)$. Its logarithmic potential
on the boundary satisfies the augmented form of Symm's equation

```math
\frac1{2\pi}\int_0^{2\pi}
 \log|z(\theta)-z(\tau)|\rho(\tau)\,d\tau=c,
\qquad
\frac1{2\pi}\int_0^{2\pi}\rho(\tau)\,d\tau=1,
\qquad c=\log\mathrm{cap}(K_b).
```

Both the density and $c$ are unknown. Keeping the mass constraint and $c$
in the same linear system avoids the degeneracy of an unaugmented
first-kind equation when the capacity equals one.

For product integration, split the kernel into

$$
\log|z(\theta)-z(\tau)|
=\log\left|2\sin\frac{\theta-\tau}{2}\right|
+\log\left|
\frac{z(\theta)-z(\tau)}{2\sin((\theta-\tau)/2)}
\right|.
$$

The diagonal value of the second term is $\log|z'(\theta)|$. Its integral
is approximated by the periodic trapezoidal rule on midpoint nodes. The
first term is integrated against the trigonometric interpolant of the
density using its exact Fourier multipliers: zero in frequency zero and
$-1/(2|k|)$ in frequency $k\ne0$, including $-1/N$ for the Nyquist
frequency of an even $N$-node mesh. An inverse FFT forms the circulant
quadrature matrix. The resulting dense augmented linear system gives $c$.

The boundary has a corner at its positive-real endpoint. We apply the
change of variable

$$
\phi=2\pi I_{\theta/(2\pi)}(4,4),
$$

where $I$ is the regularized incomplete beta function. Its derivative
vanishes cubically at both ends, concentrating nodes on the two sides of
that corner. Midpoint nodes never sample the corner itself. The diagonal
subtraction handles the local logarithmic singularity; grading addresses
the remaining corner regularity. No convergence theorem specific to this
implementation is claimed here.

## Parametrization of the affine boundary

Set $x=|p|\le y=|1-p|$ on one arc. The boundary condition gives

```math
y=x^{-1/b}-x,\qquad
\mathrm{Re}\,p=\frac{1+x^2-y^2}{2},\qquad
\mathrm{Im}\,p=\sqrt{x^2-(\mathrm{Re}\,p)^2},\qquad
z=\frac1{p(1-p)}.
```

The negative-real endpoint is determined by the unique positive solution
$x_-(1+2x_-)^b=1$, and the positive-real endpoint by
$x_+=2^{-b/(1+b)}$. On each half of the boundary we use

$$
u=\frac{\min(\phi,2\pi-\phi)}{\pi},\qquad
x=x_-+(x_+-x_-)(1-u)^2.
$$

The square removes the square-root parametrization singularity at the
smooth negative-real endpoint. Reflection joins the two arcs; the
positive-real corner occurs at $\phi=0=2\pi$. Derivatives are evaluated
analytically by the chain rule. Brent's method locates the zero of the
computed $\log\mathrm{cap}(K_b)$ inside $[0.375,0.380]$.

## Convergence and validation

The recorded run uses NumPy 2.3.5, SciPy 1.17.0, float64 arithmetic and
grading order four. Here **$N$ counts nodes on the entire boundary**, so
there are $N/2$ nodes on each half-arc.

| $N$ | Estimated $b_{\ast}$ |
| ---: | ---: |
| 128 | 0.377524629778724 |
| 256 | 0.377524629752053 |
| 512 | 0.377524629751636 |
| 1024 | 0.377524629751629 |
| 2048 | 0.377524629751629 |

The table records more digits than the estimate quoted at the top so that
mesh agreement can be assessed. The last two meshes agree to approximately
double precision, and even the 128-node result differs from the finest
result by less than $3\times10^{-11}$. Mesh agreement is evidence of
numerical stability, not a rigorous error estimate: shared discretization
bias and floating-point errors are not enclosed by this experiment.

Three reference geometries validate the kernel normalization and corner
treatment. A disk of radius two has capacity two; an ellipse with semiaxes
two and one has capacity $3/2$. Both are reproduced to double precision
on all listed meshes. For the square $[-1,1]^2$, the exact capacity is

$$
\frac{\Gamma(1/4)^2}{2\pi^{3/2}}
=1.180340599016096\ldots.
$$

The square is graded at all four corners:

| $N$ | Computed square capacity | Absolute error |
| ---: | ---: | ---: |
| 128 | 1.1803402261984 | $3.73\times10^{-7}$ |
| 256 | 1.1803405879818 | $1.10\times10^{-8}$ |
| 512 | 1.1803405987161 | $3.00\times10^{-10}$ |
| 1024 | 1.1803405990083 | $7.8\times10^{-12}$ |

For additional normalization checks, the computed values near the
original certified endpoints are

$$
\log\mathrm{cap}(K_{0.375})\approx-0.00222060450477,
\qquad
\log\mathrm{cap}(K_{0.380})\approx+0.00217088193007.
$$

The complete machine-readable output, including the 2048-node square
validation, discrete residuals and package versions, is in
[`capacity_threshold_numerical.json`](../scripts/capacity_threshold_numerical.json).
A small residual certifies only that the computed vector nearly satisfies
the discretized equations; it does not bound the error of the integral
equation approximation.

## Reproduction

With NumPy and SciPy installed, run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python scripts/capacity_threshold.py \
  --meshes 128 256 512 1024 2048 --output capacity_numerical_local.json
```

The thread setting is an optional performance choice. The algorithm uses
$O(N^2)$ storage and a dense $O(N^3)$ solve at each trial parameter. Very
fine or excessively graded meshes can lose distinct boundary points in
float64; the script rejects detected coalescence and nonfinite boundary
data. This optional script is separate from the standard-library exact
checkers and is not required by the exact-verification workflow.

## Conformal-radius interpretation

Let

```math
D=\{p:\min(|p|,|1-p|)(|p|+|1-p|)^b<1\},\qquad
\Omega_b=\{p(1-p):p\in D\}.
```

The radial description proves that $\Omega_b$ is a bounded simply
connected Jordan domain containing zero. If $F:\mathbb D\to\Omega_b$
has $F(0)=0$ and $F'(0)=r>0$, then

$$
\zeta\longmapsto\frac1{F(1/\zeta)}
=\frac\zeta r+O(1)
$$

maps the exterior disk conformally onto the exterior of $K_b$. Hence

$$
\mathrm{cap}(K_b)=\frac1{r(\Omega_b,0)}.
$$

Thus the reciprocal-conformal-radius characterization is correct for the
image domain in the $s=p(1-p)$ plane. The quadratic map is not globally
univalent on $D$, so its image domain must be specified. If instead one
starts with $`D_0=\{p:|p|(|p|+|1-p|)^b<1\}`$, its image is the same:
$D=D_0\cup(1-D_0)$ and $p(1-p)$ is invariant under $p\mapsto1-p$.

## References

For mesh grading in logarithmic first-kind integral equations, see
Y. Yan and I. H. Sloan, *Mesh Grading for Integral Equations of the First
Kind with Logarithmic Kernel*, SIAM Journal on Numerical Analysis **26**
(1989), 574–587,
[doi:10.1137/0726034](https://doi.org/10.1137/0726034).
Their Galerkin analysis is related background; it is not an error theorem
for the product-integration code used here.

For capacity normalization, the disk/ellipse/square formulas above, and a
different boundary-integral method based on the Neumann kernel, see
J. Liesen, O. Sète and M. M. S. Nasser, *Fast and accurate computation of
the logarithmic capacity of compact sets*, Computational Methods and
Function Theory **17** (2017), 689–713, especially Table 1 and Section 3;
[arXiv:1507.05793](https://arxiv.org/abs/1507.05793),
[doi:10.1007/s40315-017-0207-1](https://doi.org/10.1007/s40315-017-0207-1).
The present code uses the equilibrium-measure equation described above,
not that paper's Neumann-kernel implementation.
