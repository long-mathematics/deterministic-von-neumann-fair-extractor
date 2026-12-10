# Certified capacity thresholds and the RIES search

For the unrestricted affine deadline, the optimal slope is $C_{\rm opt}=1+b_*$, where $\operatorname{cap}(K_{b_*})=1$. A separate obstruction to balancing finite groups involves $\beta$, where $\operatorname{cap}(\overline{\Omega_\beta})=1$. Its area relaxation $b_0$ satisfies $|\Omega_{b_0}|=\pi$. The three equations have different roots. The strict enclosures below come from the [SageMath verifier](../scripts/verified_constants/run_checks.py). The domains and the monotonicity arguments are in the [threshold note](capacity-threshold-pass.md) and the [finite-group proof](affine-optimality-and-finite-groups.md).

| Parameter | Strict lower endpoint | Strict upper endpoint |
| --- | --- | --- |
| $b_*$ | 0.3775246297516415785858472570018700196221 | 0.3775246297516415785858472570018700196222 |
| $\beta$ | 0.44852830062458345088972473983209719 | 0.44852830062458345088972473983209720 |
| $b_0$ | 0.4449252795145648371458090516940147695621 | 0.4449252795145648371458090516940147695622 |

In particular, every extractor subject to the finite-group hypothesis in the [separate-balance proposition](affine-optimality-and-finite-groups.md#2-a-uniform-gap-for-every-separately-balanced-finite-grouping) has $\limsup T(L)/L\ge 1+\beta>1.44852830062458345088972473983209719$. Sharpness of this obstruction is open. The older [floating-point mesh table](numerical-capacity.md#convergence-and-validation) gave $b_*=0.377524629751629$ on rounding its finest mesh. This differs from the enclosed root by about $1.26\times10^{-14}$. Its originally quoted estimate $0.37752462975$ stands.

## From a harmonic witness to an enclosure

Write $s=p(1-p)$ and $t=1/s$. The bounded domain $\Omega_b$ in the $s$-plane contains the origin. Its inversion is the exterior of $K_b$, up to the boundary. For a bounded simply connected Jordan domain $U$ containing zero, let $r(U,0)$ be its conformal radius. If $F$ maps the disk to $U$ with $F(0)=0$ and $F'(0)>0$, then the real part of the analytic logarithm of $z/F^{-1}(z)$ extends $\log |z|$ harmonically from the boundary. Its value at zero is $\log r(U,0)$. Inversion gives

$$
\log r(\Omega_b,0)=-\log\operatorname{cap}(K_b),\qquad
\log r(\operatorname{int}K_b,0)=-\log\operatorname{cap}(\overline{\Omega_b}).
$$

Take an explicit real harmonic function $H$ continuous up to the boundary. The maximum principle gives

$$
|\log r(U,0)-H(0)|\le \sup_{\partial U}|H(z)-\log |z||.
$$

Each row below uses its own witness. The checker treats the finite decimal coefficients as exact rational inputs to outward-rounded interval arithmetic. The least-squares fit used to choose them has no role in the error bound. Values of $H(0)$ in the table are rounded. The comparison with the residual uses the full interval.

| Endpoint | $H(0)$, approximately | Proved upper bound on boundary error |
| --- | ---: | ---: |
| $b_*$ lower | $+1.7994\times10^{-41}$ | $2.18\times10^{-42}$ |
| $b_*$ upper | $-6.9833\times10^{-41}$ | $8.69\times10^{-42}$ |
| $\beta$ lower | $-2.3302\times10^{-36}$ | $4.09\times10^{-37}$ |
| $\beta$ upper | $+6.4192\times10^{-36}$ | $7.19\times10^{-37}$ |

### The boundary and the witnesses

Let $A=2^{1/(1+b)}$, $S=A(1+v)$ and $h=S-2S^{-b}$. The physical arc is $0\le v\le V$ with $h(V)=1$. Indeed the smaller branch modulus on the boundary is $S^{-b}$, so $h$ is the difference of the two branch moduli. The elliptic coordinates of $p$ give the following expressions for $s=u+iw$ on the upper half of the image boundary.

$$
u=\frac{S^2-(2S^2-1)h^2}{4},\qquad
w^2=\frac{S^2 h^2(S^2-1)(1-h^2)}{4},\qquad
|s|=\frac{S^2-h^2}{4}.
$$

Reflection supplies the other half. The positive real tip is $s_0=A^2/4$. All witnesses have real coefficients. For $U=\Omega_b$ the basis consists of $\operatorname{Re}(s^k)$, $0\le k\le75$, and $\operatorname{Re}((1-s/s_0)^{j\alpha+k})$ for the 78 integer pairs stored in the witness. Here

$$
\alpha=\frac{\pi}{2\bigl(\pi-\arctan((1+b)\sqrt{A^2-1})\bigr)}.
$$

The principal branch is analytic on the interior since the positive real ray from $s_0$ lies outside the radial domain. Every fractional term extends continuously to the tip with value zero. For $U=\operatorname{int}K_b$ the basis consists of $\operatorname{Re}(t^k)$ for $0\le k\le52$ and 290 terms $\operatorname{Re}(d/(1/s_0+d-t))$, with $d>0$. All poles lie on the exterior real ray. The exact lists are in the [four witnesses](../scripts/verified_constants/witnesses/).

### Checking the whole boundary

On each subinterval of $v$, the checker encloses the residual on the Bernstein ellipse of parameter $2$ after scaling the subinterval to $[-1,1]$. The rectangle with real semiaxis $5/4$ and imaginary semiaxis $3/4$ contains that ellipse. Interval evaluation gives an upper bound $M$ on the holomorphic continuation there. Symmetric power means continue the sampled real parts. For fractional powers the two bases are $(-\delta\pm i\sqrt{w^2})/s_0$, where $\delta=u-s_0$. The checker either puts both bases in the right half-plane, where their symmetric mean continues through a square-root collision, or proves that $w^2$ and $\delta^2+w^2$ exclude zero on the rectangle. In the latter case analytic square roots and logarithms exist there. For real exponents the magnitude of a complex power is independent of the logarithm branch. Rational denominators are checked separately and the argument of the continued logarithm of the modulus has positive real part. Subdivision handles a failed analytic bound.

Let $E$ bound the residual at all $n$ first-kind Chebyshev nodes. Then the sup norm of the residual on the real panel is at most

$$
(3+\log n)E+8M\,2^{-n}.
$$

For the tail, the Chebyshev coefficients are bounded by $2M\,2^{-k}$ for $k\ge1$, by the Laurent expansion on the ellipse. Aliasing a Chebyshev term at the nodes gives a signed lower-degree term or zero, hence the interpolation error is bounded by twice the sum from $k=n$ onward. For the interpolant, reflect the samples to $2n$ equally spaced midpoint angles and use the Dirichlet kernel $D_{n-1}$ divided by $2n$. The Nyquist coefficient vanishes by reflection. At angular distance $d\in[0,\pi]$, $|D_{n-1}|\le\min(2n,\pi/d)$. On each side of the evaluation angle there is at most one sample per half-open interval of width $\pi/n$. The closest interval contributes at most 2 in total, and the others sum to at most $\sum_{j=1}^n1/j\le 1+\log n$. The endpoint segments containing a fractional branch point or an uncertain physical endpoint are bounded directly. These bounds and the maximum principle certify both threshold crossings.

For the area crossing, reflection and Green's formula give $|\Omega_b|=-2\int_0^V w(v)u'(v)\,dv$. Bisection encloses $V$. The [area checker](../scripts/verified_constants/area.py) uses validated Arb quadrature up to the lower endpoint of that enclosure and bounds the remaining integral by its length times an interval bound on the integrand. The signs of $|\Omega_b|-\pi$ at the stated endpoints are respectively positive and negative.

## Arithmetic information

A level-5 default [RIES](https://www.mrob.com/pub/ries/) search on $b_*$ reported a closest root about $1.93\times10^{-13}$ away. It lies outside the certified interval. Restricted algebraic searches and searches on $2^{1/(1+b_*)}$, $S_{\max}$, $5^{b_*}$ and $e^{b_*}$ likewise supplied no verified identity. RIES recovered $C_*-1=\log(\varphi^2)/\log5$ on the separately balanced dyadic control. The arithmetic nature of $b_*$ remains open.

The enclosure also gives finite exact exclusions. Any rational $b_*$ in lowest terms has denominator at least **60,705,787,766,937,833,811**. This is the least denominator anywhere in the interval. The [arithmetic checker](../scripts/verified_constants/algebraic.py) finds two enclosing Farey neighbors of determinant one whose mediant is inside the interval. Every fraction strictly between them has denominator at least the sum of theirs.

No nonzero integer polynomial with the indicated maximum degree and maximum absolute coefficient vanishes at any point of the interval.

| Maximum degree | Coefficient bound |
| ---: | ---: |
| 2 | 9,003,995,383,158 |
| 3 | 1,201,745,994 |
| 4 | 20,640,706 |
| 5 | 1,022,479 |
| 6 | 102,231 |
| 7 | 18,884 |
| 8 | 5,041 |

For an interval $I=[L,U]$ with midpoint $x$, take $N=10^{40}$ and round $Nx^j$ to an integer $m_j$ for $0\le j\le d$. Reduce the row lattice with basis $(e_j,m_j)$. If $P(y)=\sum a_j y^j=0$ for some $y\in I$ and $|a_j|\le H$, the lattice vector $(a_0,\ldots,a_d,\sum a_jm_j)$ has squared norm at most $H^2(d+1+\Delta^2)$, where $\Delta=\sum_j\max_{y\in I}|m_j-Ny^j|$. Each maximum occurs at an endpoint since $I$ is positive. The checker verifies a unimodular change of basis and computes its Gram-Schmidt vectors over the rationals. The shortest of their lengths bounds every nonzero lattice vector from below by projecting away the basis rows before its last nonzero coefficient. The lower bound strictly exceeds the putative vector length for each tabulated $H$.

Two explicit constants admit a stronger arithmetic classification. Put $S=(\sqrt7+\sqrt3)/2$ and let $v<1$ be the positive solution of $v+v^{-1}=S$. The [dyadic paper](../deterministic_von_neumann_fair_extractor.tex) and [grouped lower-bound proof](global-affine-constant.tex) establish irrationality of the two exponents in

$$
5^{C_*-1}=\varphi^2,\qquad S^{C_4^{\rm lb}-1}=v^{-1}.
$$

Both bases and both right-hand sides are algebraic. By the [Gelfond-Schneider theorem](https://www.cambridge.org/core/books/abs/irrational-numbers/gelfondschneider-theorem/BEB195D155B5E21FC90467893CFBEE6E), each exponent, and thus each displayed slope or lower bound, is transcendental.

Finally, the [logarithmic-savings theorem](../logarithmic_capacity_fair_extraction.tex) defines two functions of $b_*$. With $(S_{\max}-1)S_{\max}^{b_*}=2$ they give

$$
\kappa=\frac1{4\log S_{\max}}\approx0.281524495972316740,\qquad
\lambda_0=\frac{3(1+b_*)}{4\log2}\approx1.490510964033824044.
$$

These bound the optimal logarithmic coefficient from below and above. Its value remains open, as do the optimal additive allowance and the exact zero-allowance slope.
